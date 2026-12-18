#!/usr/bin/env python3
"""Inspect one local cohomology presentation or reduce a cochain from a BP3 run."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from bp3_local_reduce import LocalReducer


def load_inspection(run_dir, *, native_basis_only=False):
    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    if (manifest["schema_version"], manifest["prime"], manifest["status"]) != (
        1, 3, "passed_bounded_modular_checks"
    ):
        raise ValueError("expected a BP3 run with passed bounded modular checks")

    path = run_dir / "reports" / "complex.json"
    if native_basis_only:
        from bp3_run_reports import inspection, sha256
        digest = sha256(path)
    else:
        content = path.read_bytes()
        digest = hashlib.sha256(content).hexdigest()
    if digest != manifest["data_sha256"]["reports/complex.json"]:
        raise ValueError("recorded computation data changed: reports/complex.json")
    if native_basis_only:
        # The C++ reducer rebuilds the differentials and Bockstein tables.
        # Only the recorded basis and metadata are needed on the Python side.
        with inspection(path) as (core, _):
            data = {key: core[key] for key in ("schema_version", "prime", "bounds", "verification", "cochains")}
    else:
        data = json.loads(content)
    if (data["schema_version"], data["prime"]) != (1, 3):
        raise ValueError("expected a version 1 BP3 inspection export")
    bounds = data["bounds"]
    checks = data["verification"]
    if (checks["saved_maps_match_reconstruction"] is not True
            or checks["chain_check"]["status"] != "verified_modulo"
            or checks["chain_check"]["known_digits"] != bounds["known_digits"]):
        raise ValueError("inspection export lacks the recorded matrix and chain checks")
    if bounds != manifest["inspection_bounds"] or checks != manifest["verification"]:
        raise ValueError("inspection metadata disagree with the run manifest")
    source = {"run_dir": str(run_dir), "complex_json": str(path), "complex_sha256": digest,
              "bounds": bounds, "verification": checks}
    return data, source


def index_by(items, key):
    result = {}
    for item in items:
        index = item[key]
        if type(index) is not int or index < 0 or index in result:
            raise ValueError(f"invalid or duplicate {key}: {index!r}")
        result[index] = item
    return result


def dense_vector(terms, positions):
    values = [0] * len(positions)
    for index, term in index_by(terms, "index").items():
        if index not in positions:
            raise ValueError(f"term at index {index} lies outside the local bidegree")
        coefficient = term["coefficient"]
        if not isinstance(coefficient, str) or not re.fullmatch(r"-?[0-9]+", coefficient):
            raise ValueError("expected an exact decimal coefficient string")
        values[positions[index]] = int(coefficient)
    return tuple(values)


def local_reducer(data, s, t, digits=None):
    bounds = data["bounds"]
    length = bounds["resolution_length"]
    recorded_digits = bounds["known_digits"]
    if not 0 <= length <= 39 or not 0 <= bounds["max_internal_degree"] <= 511:
        raise ValueError("invalid recorded resolution bounds")
    if not 0 <= s <= length or not 0 <= t <= bounds["max_internal_degree"]:
        raise ValueError("requested bidegree lies outside the recorded range")
    digits = recorded_digits if digits is None else digits
    if not 1 <= digits <= recorded_digits <= 40:
        raise ValueError(f"known digits must be in 1..{recorded_digits}")
    cutoffs = bounds["bockstein_cutoffs"]
    if len(cutoffs) != length or any(not 0 <= c < recorded_digits for c in cutoffs):
        raise ValueError("invalid recorded coefficient Bockstein cutoffs")

    cochains = index_by(data["cochains"], "s")
    maps = index_by(data["differentials"], "source_s")
    if cochains.keys() != set(range(length + 1)) or not maps.keys() <= set(range(length)):
        raise ValueError("incomplete or unexpected stored cochain degrees or maps")
    for k, cochain in cochains.items():
        if cochain["differential_available"] is not (k in maps):
            raise ValueError(f"inconsistent outgoing map availability in degree {k}")
    bases = {}
    positions = {}
    local_bases = {}
    for k in (s - 1, s, s + 1):
        basis = index_by(cochains[k]["basis"], "index") if k in cochains else {}
        bases[k] = basis
        local_indices = sorted(i for i, item in basis.items() if item["internal_t"] == t)
        positions[k] = {index: j for j, index in enumerate(local_indices)}
        local_bases[k] = [{"id": f"p{k}_{i}", "index": i, "label": basis[i]["label"]}
                         for i in local_indices]

    def columns(k):
        if k not in maps:
            return None
        block = maps[k]
        if block["target_s"] != k + 1:
            raise ValueError(f"incorrect target degree for differential from degree {k}")
        rows = index_by(block["rows"], "source_index")
        if rows.keys() != bases[k].keys():
            raise ValueError(f"differential from degree {k} lacks a row for each basis element")
        return tuple(dense_vector(rows[i]["terms"], positions[k + 1]) for i in positions[k])

    incoming = columns(s - 1) if s else ()
    outgoing = columns(s)
    tables = index_by(data.get("bockstein_tables", []), "s")
    cycle_candidates = []
    boundary_candidates = []
    for entry in tables.get(s, {}).get("entries", []):
        if entry["internal_t"] != t:
            continue
        cycle = dense_vector(entry["full_cycle"], positions[s])
        if entry["kind"] == "untagged":
            cycle_candidates.append(cycle)
        elif entry["kind"] == "tagged":
            tag = dense_vector(entry["full_tag"], positions[s - 1])
            boundary_candidates.append((tag, cycle))
        else:
            raise ValueError(f"unknown Bockstein record kind: {entry['kind']!r}")

    reducer = LocalReducer(incoming, outgoing, len(positions[s]), len(positions[s + 1]),
                           digits, cutoff=cutoffs[s] if outgoing is not None else None,
                           cycle_candidates=cycle_candidates, boundary_candidates=boundary_candidates)
    return reducer, {"incoming": local_bases[s - 1], "current": local_bases[s],
                     "outgoing": local_bases[s + 1]}


def parse_cochain(terms, basis):
    positions = {item["id"]: i for i, item in enumerate(basis)}
    result = [0] * len(basis)
    for term in terms:
        name, separator, coefficient = term.partition("=")
        if not separator or not re.fullmatch(r"[+-]?[0-9]+", coefficient):
            raise ValueError(f"expected pS_i=INTEGER, got {term!r}")
        if name not in positions:
            raise ValueError(f"basis element {name!r} lies outside the requested bidegree")
        result[positions[name]] += int(coefficient)
    return tuple(result)


def native_queries(run_dir, binary, data, queries, *, timeout=120):
    """Run local queries against the raw files underlying a checked export."""
    run_dir = run_dir.resolve()
    binary = binary.resolve()
    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    if manifest["byte_order"] != sys.byteorder:
        raise ValueError("native BP files have a different byte order")
    bounds = data["bounds"]
    degree = bounds["max_internal_degree"]
    raw = run_dir / "raw"
    for suffix in ("etaL", "R2L", "delta", "BPgens", "BPres", "BPcpx"):
        name = f"{degree}_{suffix}"
        digest = hashlib.sha256((raw / name).read_bytes()).hexdigest()
        if digest != manifest["data_sha256"][f"raw/{name}"]:
            raise ValueError(f"recorded computation data changed: raw/{name}")

    queries = tuple(queries)
    with tempfile.TemporaryDirectory(prefix="bp3-reduce-") as directory:
        request = Path(directory) / "queries.txt"
        response = Path(directory) / "results.json"
        with request.open("w", encoding="ascii") as stream:
            print(len(queries), file=stream)
            for s, t, digits, vectors in queries:
                vectors = tuple(vectors)
                print(s, t, digits, len(vectors), file=stream)
                for terms in vectors:
                    terms = tuple(terms)
                    print(len(terms), *(str(value) for pair in terms for value in pair), file=stream)
        command = [str(binary), str(degree), str(bounds["resolution_length"]),
                   "--known-digits", str(bounds["known_digits"]),
                   "--report-s-max", str(bounds["report_s_max"]),
                   "--reduce-queries", str(request), "--output", str(response)]
        if bounds["bockstein_cutoff_mode"] == "constant" and bounds["bockstein_cutoffs"]:
            command += ["--bockstein-cutoff", str(bounds["bockstein_cutoffs"][0])]
        result = subprocess.run(command, cwd=raw, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=timeout)
        if result.returncode:
            raise RuntimeError(f"native reducer failed:\n{result.stdout[-3000:]}")
        results = json.loads(response.read_text(encoding="utf-8"))["queries"]
        if [(q["s"], q["t"]) for q in results] != [(s, t) for s, t, _, _ in queries]:
            raise ValueError("native reducer returned mismatched bidegrees")
        return results


def native_query(data, args):
    digits = args.known_digits
    if digits is not None and not 1 <= digits <= data["bounds"]["known_digits"]:
        raise ValueError("requested precision exceeds the recorded digits or is less than one")
    cochains = index_by(data["cochains"], "s")

    def basis(s):
        elements = cochains.get(s, {}).get("basis", [])
        return [{"id": f"p{s}_{i}", "index": i, "label": item["label"]}
                for i, item in sorted(index_by(elements, "index").items())
                if item["internal_t"] == args.t]

    bases = {"incoming": basis(args.s - 1), "current": basis(args.s), "outgoing": basis(args.s + 1)}
    vectors = []
    if args.term or args.zero:
        values = parse_cochain(args.term or (), bases["current"])
        vectors.append([(item["index"], value) for item, value in zip(bases["current"], values) if value])
    queries = [(args.s, args.t, -1 if digits is None else digits, vectors)]
    record, = native_queries(args.run_dir, args.native, data, queries)
    expected = {name: [item["index"] for item in entries] for name, entries in bases.items()}
    if record["bases"] != expected or len(record["reductions"]) != len(vectors):
        raise ValueError("native reducer returned mismatched basis indices or reduction count")
    return bases, record["presentation"], record["reductions"][0] if vectors else None


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path, help="existing checked BP3 run folder")
    parser.add_argument("--s", type=int, required=True, help="cohomological degree")
    parser.add_argument("--t", type=int, required=True, help="full internal degree")
    parser.add_argument("--known-digits", type=int, help="use at most this many recorded digits")
    parser.add_argument("--native", type=Path, metavar="BP3_INSPECT",
                        help="use this native inspector executable for the reduction")
    cochain = parser.add_mutually_exclusive_group()
    cochain.add_argument("--term", action="append", metavar="pS_i=INTEGER",
                         help="reduce a cochain with this term, repeat for additional terms")
    cochain.add_argument("--zero", action="store_true", help="reduce the zero cochain")
    parser.add_argument("--output", type=Path, help="write JSON to a new file instead of stdout")
    args = parser.parse_args(argv)

    try:
        data, source = load_inspection(args.run_dir.resolve(), native_basis_only=args.native is not None)
        if args.native:
            bases, presentation, reduction = native_query(data, args)
            source["reducer"] = "native_cpp"
        else:
            reducer, bases = local_reducer(data, args.s, args.t, args.known_digits)
            presentation = reducer.presentation()
            reduction = reducer.reduce(parse_cochain(args.term or (), bases["current"])) if args.term or args.zero else None
        result = {"schema_version": 1, "prime": 3, "source": source,
                  "bidegree": {"s": args.s, "t": args.t, "stem": args.t - args.s},
                  "bases": bases, "presentation": presentation}
        if reduction is not None:
            result["reduction"] = reduction
        output = json.dumps(result, indent=2) + "\n"
        if args.output:
            with args.output.open("x", encoding="utf-8") as stream:
                stream.write(output)
        else:
            sys.stdout.write(output)
    except (ArithmeticError, KeyError, OSError, RuntimeError, TypeError, ValueError,
            subprocess.SubprocessError) as exc:
        print(f"reduce_bp3: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
