#!/usr/bin/env python3
"""Evaluate the signed alpha1 lift on a primitive cycle of a saved BP3 resolution."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from bp3_coefficients import balanced, display_coefficient


ROOT = Path(__file__).resolve().parents[1]
CHECKS = ("augmentation", "signed_chain", "source_cycle", "primitive_reconstruction", "target_cycle")
REDUCED = {"zero_mod_precision", "reduced_mod_precision"}


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path, help="BP3 run folder or directory of raw native BP resolution files")
    parser.add_argument("--bin-dir", type=Path, default=ROOT / "build-p3/bp3-step1",
                        help="directory containing bp3_lift (and bp3_inspect for --reduce)")
    parser.add_argument("--max-degree", type=int, metavar="T", help="stored maximum internal degree (required for bare raw files)")
    parser.add_argument("--resolution-length", type=int, metavar="L", help="stored BP resolution length (required for bare raw files)")
    parser.add_argument("--reduce", action="store_true",
                        help="also compute source and target quotient coordinates using a checked run and the C++ reducer")
    parser.add_argument("--s", type=int, required=True, help="input cohomological degree")
    parser.add_argument("--t", type=int, required=True, help="input full internal degree")
    cochain = parser.add_mutually_exclusive_group(required=True)
    cochain.add_argument("--term", action="append", metavar="pS_i=INTEGER",
                         help="input primitive term; repeat to add terms")
    cochain.add_argument("--zero", action="store_true", help="use the zero cochain in the stated bidegree")
    parser.add_argument("--known-digits", type=int, help="use at most this many recorded digits")
    parser.add_argument("--output", type=Path, help="write the full result to a new JSON file")
    parser.add_argument("--json", action="store_true", help="print the full JSON result instead of the summary")
    return parser


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def resolution_input(args):
    location = args.run_dir.resolve()
    run = location.parent if location.name == "raw" and (location.parent / "manifest.json").is_file() else location
    manifest_path = run / "manifest.json"
    bundled = manifest_path.is_file()
    recorded_hashes = None
    raw = location
    degree, length, limit = args.max_degree, args.resolution_length, 40
    if bundled:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        if (manifest["schema_version"], manifest["prime"], manifest["byte_order"]) != (1, 3, sys.byteorder):
            raise ValueError("expected a version 1 BP3 run with native byte order")
        bounds = manifest["effective_bounds"]
        if ((degree is not None and degree != bounds["max_internal_degree"])
                or (length is not None and length != bounds["resolution_length"])):
            raise ValueError("specified raw resolution bounds disagree with the run manifest")
        degree, length, limit = bounds["max_internal_degree"], bounds["resolution_length"], bounds["known_digits"]
        raw = run / "raw"
        recorded_hashes = manifest.get("data_sha256")
        if recorded_hashes is None:
            # run_bp3_range finalizes hashes after inspection and charting. A
            # later report failure can leave a complete native resolution.
            completed = any(Path(step["argv"][0]).name == "mr_BP" and step.get("returncode") == 0
                            for step in manifest.get("commands", []))
            if manifest.get("status") == "passed_bounded_modular_checks" or not completed:
                raise ValueError("run lacks raw file hashes or evidence of a completed BP resolution")
    else:
        if degree is None or length is None:
            raise ValueError("a raw resolution needs --max-degree T and --resolution-length L")
        if args.reduce:
            raise ValueError("--reduce needs a checked run folder with its inspection report")
    if not (type(degree) is int and 0 <= degree <= 511 and type(length) is int and 0 <= length <= 39):
        raise ValueError("invalid stored resolution bounds")
    digits = limit if args.known_digits is None else args.known_digits
    if type(limit) is not int or not 1 <= digits <= limit <= 40:
        raise ValueError(f"known digits must be in 1..{limit}")
    if not 0 <= args.s or args.s + 2 > length:
        raise ValueError("alpha1 product needs the saved resolution through I^(s+2) for its outgoing signed square")
    if not 0 <= args.t or args.t + 4 > degree:
        raise ValueError("input internal degree plus the alpha1 shift 4 exceeds the saved range")

    suffixes = ["etaL", "R2L", "delta", "BPgens", "BPres"] + [f"BPmaps{s}" for s in range(length + 1)]
    hashes = {}
    for suffix in suffixes:
        name = f"{degree}_{suffix}"
        digest = sha256(raw / name)
        key = f"raw/{name}" if bundled else name
        if recorded_hashes is not None and digest != recorded_hashes.get(key):
            raise ValueError(f"recorded computation data changed or lacks a digest: {key}")
        hashes[key] = digest
    source = {"raw_dir": str(raw), "bounds": {"max_internal_degree": degree, "resolution_length": length,
                                             "known_digits": limit}, "native_data_sha256": hashes}
    source["hashes_checked_against_manifest"] = recorded_hashes is not None
    if bundled:
        source["run_dir"] = str(run)
    return raw, degree, length, digits, source


def input_coordinates(terms, s, modulus):
    values = {}
    for term in terms:
        match = re.fullmatch(r"p(0|[1-9][0-9]*)_(0|[1-9][0-9]*)=([+-]?[0-9]+)", term)
        if not match:
            raise ValueError(f"expected pS_i=INTEGER, got {term!r}")
        if int(match[1]) != s:
            raise ValueError(f"basis element {term.split('=')[0]} lies outside the requested filtration")
        index = int(match[2])
        values[index] = balanced(values.get(index, 0) + int(match[3]), modulus)
    # Keep even a cancelled index until the native basis has checked its bidegree.
    return values


def checked_terms(terms, s, modulus):
    result = []
    previous = -1
    for term in terms:
        index, value = term["index"], term["coefficient"]
        if type(index) is not int or index <= previous:
            raise ValueError("native lift returned invalid or unordered primitive indices")
        previous = index
        if not isinstance(value, str) or not re.fullmatch(r"-?[0-9]+", value):
            raise ValueError("native lift returned an invalid primitive coefficient")
        coefficient = int(value)
        if coefficient != balanced(coefficient, modulus) or coefficient == 0:
            raise ValueError("native lift returned noncanonical primitive coordinates")
        result.append({**term, "id": f"p{s}_{index}"})
    return result


def checked_reduction(record, bases, digits, cochain):
    expected = {name: [item["index"] for item in values] for name, values in bases.items()}
    if record["bases"] != expected or len(record["reductions"]) != 1:
        raise ValueError("native reducer returned mismatched basis indices or reduction count")
    presentation, reduction = record["presentation"], record["reductions"][0]
    values = {item["index"]: item["coefficient"] for item in cochain}
    expected_input = [values.get(item["index"], "0") for item in bases["current"]]
    if (presentation["status"] != "presented_mod_precision"
            or presentation["input_digits"] != digits
            or not 1 <= presentation["known_digits"] <= digits
            or reduction["input_digits"] != digits
            or reduction["known_digits"] != presentation["known_digits"]
            or reduction["input"] != expected_input
            or reduction["status"] not in REDUCED
            or reduction["identity_verified"] is not True
            or reduction["cycle_check"]["status"] != "cycle_mod_precision"):
        raise ValueError("native reducer did not verify the primitive cycle and reduction identity")
    return {"bases": bases, "presentation": presentation, "reduction": reduction}


def add_diagnostics(result, binary):
    from reduce_bp3 import index_by, load_inspection, native_queries

    run_dir = Path(result["source"]["run_dir"])
    data, inspection_source = load_inspection(run_dir, native_basis_only=True)
    if any(data["bounds"][key] != value for key, value in result["source"]["bounds"].items()):
        raise ValueError("inspection bounds disagree with the saved resolution")
    cochains = index_by(data["cochains"], "s")

    def basis_at(s, t):
        items = index_by(cochains.get(s, {}).get("basis", []), "index")
        return [{"id": f"p{s}_{i}", "index": i, "label": item["label"]}
                for i, item in sorted(items.items()) if item["internal_t"] == t]

    queries = []
    local = []
    for degree, cochain in ((result["input_bidegree"], result["input_cochain"]),
                            (result["target_bidegree"], result["product_cochain"])):
        s, t = degree["s"], degree["t"]
        bases = {name: basis_at(s + offset, t) for name, offset in (("incoming", -1), ("current", 0), ("outgoing", 1))}
        by_index = index_by(bases["current"], "index")
        for term in cochain:
            item = by_index.get(term["index"])
            if item is None or term.get("label", item["label"]) != item["label"]:
                raise ValueError("native primitive coordinates disagree with the inspection basis")
            term["label"] = item["label"]
        vector = [(term["index"], int(term["coefficient"])) for term in cochain]
        queries.append((s, t, result["known_digits"], [vector]))
        local.append((bases, cochain))
    records = native_queries(run_dir, binary, data, queries)
    if len(records) != 2:
        raise ValueError("native reducer returned an incorrect query count")
    for side, record, (bases, cochain) in zip(("input", "target"), records, local):
        result[side] = checked_reduction(record, bases, result["known_digits"], cochain)
    result["result_kind"] = "reduced_product"
    result["source"].update(inspection_source, reducer="native_cpp")


def compute_product(args):
    raw, degree, length, digits, source = resolution_input(args)
    input_bidegree = {"s": args.s, "t": args.t, "stem": args.t - args.s}
    target_bidegree = {"s": args.s + 1, "t": args.t + 4, "stem": args.t + 3 - args.s}
    modulus = 3 ** digits
    values = input_coordinates(args.term or (), args.s, modulus)
    names = ("bp3_lift", "bp3_inspect") if args.reduce else ("bp3_lift",)
    binaries = {name: args.bin_dir.resolve() / name for name in names}
    for name, path in binaries.items():
        if not path.is_file() or not os.access(path, os.X_OK):
            raise ValueError(f"missing executable: {path}; build the {name} target first")
    source.update(lift="native_cpp", binaries={name: {"path": str(path), "sha256": sha256(path)}
                                              for name, path in binaries.items()})
    with tempfile.TemporaryDirectory(prefix="bp3-product-") as directory:
        output = Path(directory) / "evaluation.json"
        command = [str(binaries["bp3_lift"]), str(raw), str(degree), str(length),
                   "alpha1", "--through-s", str(args.s), "--max-source-degree", str(args.t),
                   "--known-digits", str(digits), "--evaluate-s", str(args.s),
                   "--evaluate-t", str(args.t), "--evaluate-output", str(output)]
        for index, value in values.items():
            command += ["--term", f"{index}={value}"]
        if not values:
            command.append("--zero")
        completed = subprocess.run(command, text=True, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, timeout=120)
        if completed.returncode:
            raise RuntimeError(f"native lift evaluation failed:\n{completed.stdout[-3000:]}")
        evaluation = json.loads(output.read_text(encoding="utf-8"))
    if (evaluation["schema_version"] != 1 or evaluation["prime"] != 3
            or evaluation["operation"] != "alpha1_action"
            or evaluation["known_digits"] != digits
            or evaluation["source_bidegree"] != input_bidegree
            or evaluation["target_bidegree"] != target_bidegree):
        raise ValueError("native lift returned mismatched operation, bidegrees, or precision")
    checks = evaluation["verification"]
    if checks["known_digits"] != digits or any(checks[name] is not True for name in CHECKS):
        raise ValueError("native lift evaluation lacks the required signed and primitive checks")
    actual_input = checked_terms(evaluation["input"], args.s, modulus)
    if {term["index"]: int(term["coefficient"]) for term in actual_input} != {i: v for i, v in values.items() if v}:
        raise ValueError("native lift returned mismatched input coordinates")
    product = checked_terms(evaluation["output"], args.s + 1, modulus)
    squares = evaluation["squares"]
    if [square["k"] for square in squares] != list(range(args.s + 1)):
        raise ValueError("native lift did not report every requested signed square")
    for square in squares:
        if not (type(square["rows_checked"]) is int and type(square["nonzero_rows"]) is int
                and 0 <= square["nonzero_rows"] <= square["rows_checked"]):
            raise ValueError("native lift returned invalid signed-square counts")

    result = {"schema_version": 2, "prime": 3, "operation": "alpha1_action", "result_kind": "primitive_cocycle",
              "order_convention": "F_alpha1(beta)", "source": source,
              "input_bidegree": input_bidegree, "target_bidegree": target_bidegree,
              "known_digits": digits, "input_cochain": actual_input, "product_cochain": product,
              "lift_verification": checks, "squares": squares}
    if args.reduce:
        add_diagnostics(result, binaries["bp3_inspect"])
    return result


def format_cochain(terms, digits):
    pieces = []
    modulus = 3 ** digits
    for item in terms:
        coefficient = display_coefficient(int(item["coefficient"]), modulus)
        if not coefficient:
            continue
        magnitude = abs(coefficient)
        term = item["id"]
        if magnitude != 1:
            scalar = f"({magnitude})" if magnitude.denominator > 1 else str(magnitude)
            term = f"{scalar}*{term}"
        if pieces:
            pieces.append(" - " if coefficient < 0 else " + ")
        elif coefficient < 0:
            pieces.append("-")
        pieces.append(term)
    return "".join(pieces) or "0"


def format_dense(vector, basis, digits):
    return format_cochain([{**item, "coefficient": str(value)}
                           for item, value in zip(basis, vector) if int(value)], digits)


def format_result(result):
    bidegree = result["target_bidegree"]
    lift_digits = result["known_digits"]
    lines = [f"alpha1 acting on {format_cochain(result['input_cochain'], lift_digits)}",
             f"Product representative: {format_cochain(result['product_cochain'], lift_digits)} (mod 3^{lift_digits})",
             f"Target (s,t,stem) = ({bidegree['s']},{bidegree['t']},{bidegree['stem']})"]
    lines.append(f"Verified signed lift, primitive reconstruction, and cycle equations modulo 3^{result['known_digits']}")
    if result["result_kind"] == "primitive_cocycle":
        return "\n".join(lines)
    target = result["target"]
    reduction, presentation = target["reduction"], target["presentation"]
    digits = reduction["known_digits"]
    if reduction["status"] == "zero_mod_precision":
        lines.append(f"Product class: 0 modulo 3^{digits}")
    else:
        coordinates = reduction["normal_coordinates"]
        factors = presentation["cyclic_factors"]
        lines.append("Product class: " + " + ".join(
            f"{value}*{factor['id']}" for factor, value in zip(factors, coordinates) if int(value))
                     + f" modulo 3^{digits}")
        for factor, value in zip(factors, coordinates):
            if not int(value):
                continue
            generator = format_dense(factor["cochain"], target["bases"]["current"], lift_digits)
            exponent = factor["annihilator_exponent"]
            order = f"order 3^{exponent}" if exponent is not None else "no visible relation"
            lines.append(f"  {factor['id']} = [{generator}]; {order} at {factor['known_digits']} digits")
    witness = format_dense(reduction["preimage"], target["bases"]["incoming"], digits)
    lines.append(f"Reduction witness h: {witness}")
    lines.append(f"Verified w = sum(normal_i*g_i) + d(h) modulo 3^{digits}; residual 0")
    return "\n".join(lines)


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        if args.output is not None and args.output.exists():
            raise ValueError(f"output already exists: {args.output}")
        result = compute_product(args)
        if args.output is not None:
            with args.output.open("x", encoding="utf-8") as stream:
                json.dump(result, stream, indent=2)
                stream.write("\n")
        if args.json:
            sys.stdout.write(json.dumps(result, indent=2) + "\n")
        else:
            print(format_result(result))
            if args.output is not None:
                print(f"Full result: {args.output.resolve()}")
    except (ArithmeticError, KeyError, OSError, RuntimeError, TypeError, ValueError,
            subprocess.SubprocessError) as exc:
        print(f"product_bp3: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
