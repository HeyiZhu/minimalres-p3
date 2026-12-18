#!/usr/bin/env python3
"""Print and export the ordered products of the additive generators in a saved BP3 range."""

import argparse
from collections import defaultdict
import csv
from dataclasses import dataclass
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from bp3_coefficients import balanced
from bp3_product_coordinates import chart_coordinates
from bp3_run_reports import sha256
from product_bp3 import CHECKS, checked_terms, format_cochain
from reduce_bp3 import native_queries


ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("left_id", "left_name", "left_s", "left_t", "left_stem",
          "right_id", "right_name", "right_s", "right_t", "right_stem",
          "target_s", "target_t", "target_stem", "product_cochain", "class_coordinates",
          "status", "cycle_digits", "quotient_digits", "swap_sign", "swap_verified")


@dataclass
class Generator:
    id: str
    name: str
    s: int
    t: int
    terms: list

    @property
    def stem(self):
        return self.t - self.s


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path, help="checked run containing reports/anss-e2.json")
    parser.add_argument("--bin-dir", type=Path, default=ROOT / "build-p3/bp3-baseline",
                        help="directory containing bp3_lift and bp3_inspect")
    parser.add_argument("--max-degree", type=int, metavar="T", help="maximum internal degree of inputs and targets")
    parser.add_argument("--max-s", type=int, metavar="S", help="maximum filtration of inputs and targets")
    parser.add_argument("--max-stem", type=int, metavar="X", help="optional maximum stem of inputs and targets")
    parser.add_argument("--output", type=Path, metavar="CSV", help="new CSV file (default: in the run's reports directory)")
    return parser


def checked_chart(root):
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    if (manifest["schema_version"], manifest["prime"], manifest["status"], manifest["byte_order"]) != (
            1, 3, "passed_bounded_modular_checks", sys.byteorder):
        raise ValueError("expected a checked native BP3 run for this byte order")
    hashes = manifest["data_sha256"]
    path = root / "reports/anss-e2.json"
    if sha256(path) != hashes.get("reports/anss-e2.json"):
        raise ValueError("additive chart disagrees with its run manifest")
    chart = json.loads(path.read_text(encoding="utf-8"))
    bounds = chart["bounds"]
    checks = manifest["verification"]
    if ((chart["schema_version"], chart["prime"]) != (1, 3) or bounds != manifest["inspection_bounds"]
            or checks["saved_maps_match_reconstruction"] is not True
            or checks["chain_check"]["status"] != "verified_modulo"
            or checks["chain_check"]["known_digits"] != bounds["known_digits"]):
        raise ValueError("chart and primitive verification bounds disagree")
    if (chart["source"]["sha256"] != hashes.get("reports/complex.json")
            or sha256(root / "reports/complex.json") != chart["source"]["sha256"]):
        raise ValueError("additive chart and checked primitive complex disagree")
    suffixes = ["etaL", "R2L", "delta", "BPgens", "BPres"]
    suffixes.extend(f"BPmaps{s}" for s in range(bounds["resolution_length"] + 1))
    for suffix in suffixes:
        key = f"raw/{bounds['max_internal_degree']}_{suffix}"
        if sha256(root / key) != hashes.get(key):
            raise ValueError(f"raw resolution disagrees with its run manifest: {key}")
    return chart


def select_inputs(chart, max_s, max_t, max_stem):
    groups = {}
    generators = []
    for group in chart["groups"]:
        s, t = group["s"], group["internal_t"]
        if s > max_s or t > max_t or (max_stem is not None and t - s > max_stem):
            continue
        if group["status"] not in ("certified_unit", "certified_cyclic_decomposition", "certified_zero"):
            raise ValueError(f"additive group at (s,t)=({s},{t}) is {group['status']}; cannot enumerate all generators")
        groups[s, t] = group
        for factor in group["factors"]:
            if factor["cycle_known_digits"] != chart["bounds"]["known_digits"]:
                raise ValueError(f"{factor['id']} lacks a cocycle at the saved precision")
            generators.append(Generator(factor["id"], factor.get("familiar_name", {}).get("label", ""),
                                        s, t, factor["representative"]))
    return groups, sorted(generators, key=lambda g: (g.t, g.s, g.id))


def pairs_in_range(generators, max_s, max_t, max_stem):
    return [(a, b) for a in generators for b in generators
            if a.s + b.s <= max_s and a.t + b.t <= max_t
            and (max_stem is None or a.stem + b.stem <= max_stem)]


def write_vector(stream, command, gen):
    print(command, gen.s, gen.t, *(f"{v['index']}={v['coefficient']}" for v in gen.terms), file=stream)


def bidegree(s, t):
    return {"s": s, "t": t, "stem": t - s}


def verified_product(result, a, b, digits):
    if ((result["schema_version"], result["prime"], result["operation"], result["known_digits"])
            != (1, 3, "yoneda_action", digits)
            or result["multiplier_bidegree"] != bidegree(a.s, a.t)
            or result["source_bidegree"] != bidegree(b.s, b.t)
            or result["target_bidegree"] != bidegree(a.s + b.s, a.t + b.t)):
        raise ValueError("native lift returned mismatched factors, target, or precision")
    checks = result["verification"]
    if checks["known_digits"] != digits or any(checks[k] is not True for k in ("multiplier_cycle", *CHECKS)):
        raise ValueError("native lift failed a signed chain or primitive cochain check")
    squares = result["squares"]
    if ([square["k"] for square in squares] != list(range(len(squares))) or len(squares) <= b.s
            or any(not 0 <= square["nonzero_rows"] <= square["rows_checked"] for square in squares)):
        raise ValueError("native lift did not verify every required signed square")
    modulus = 3**digits
    for key, g in (("multiplier", a), ("input", b)):
        actual = checked_terms(result[key], g.s, modulus)
        expected = {v["index"]: balanced(int(v["coefficient"]), modulus) for v in g.terms}
        if {v["index"]: int(v["coefficient"]) for v in actual} != expected:
            raise ValueError(f"native lift used a different cocycle for {g.id}")
    return checked_terms(result["output"], a.s + b.s, modulus)


def lift_products(root, binary, bounds, pairs):
    with tempfile.TemporaryDirectory(prefix="bp3-products-") as directory:
        request = Path(directory) / "batch.txt"
        response = Path(directory) / "products.jsonl"
        with request.open("w", encoding="ascii") as stream:
            last = None
            for a, b in pairs:
                if a.id != last:
                    write_vector(stream, "lift", a)
                    last = a.id
                write_vector(stream, "apply", b)
        command = [str(binary), str(root / "raw"), str(bounds["max_internal_degree"]),
                   str(bounds["resolution_length"]), "batch", "--known-digits", str(bounds["known_digits"]),
                   "--batch-input", str(request), "--evaluate-output", str(response)]
        run = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if run.returncode:
            raise RuntimeError(f"native product batch failed:\n{run.stdout[-3000:]}")
        products = []
        with response.open(encoding="utf-8") as stream:
            for a, b in pairs:
                try:
                    products.append(verified_product(json.loads(next(stream)), a, b, bounds["known_digits"]))
                except (KeyError, StopIteration, ValueError) as exc:
                    raise ValueError(f"invalid native evaluation for F_{a.id}({b.id}): {exc}") from exc
            if stream.read().strip():
                raise ValueError("native lift returned extra products")
        return products


def reduce_targets(root, binary, bounds, groups, pairs, products):
    digits = bounds["known_digits"]
    by_degree = defaultdict(list)
    for i, (a, b) in enumerate(pairs):
        by_degree[a.s + b.s, a.t + b.t].append(i)
    queries = []
    target_vectors = {}
    for (s, t), indices in by_degree.items():
        factors = groups.get((s, t), {}).get("factors", [])
        vectors = [f["representative"] for f in factors] + [products[i] for i in indices]
        target_vectors[s, t] = vectors
        queries.append((s, t, digits, [[(v["index"], int(v["coefficient"])) for v in terms]
                                       for terms in vectors]))
    records = native_queries(root, binary, {"bounds": bounds}, queries, timeout=None)
    coordinates = [None] * len(pairs)
    precisions = {}
    for record in records:
        key = record["s"], record["t"]
        values = chart_coordinates(groups.get(key), record, target_vectors[key], digits)
        prec = record["presentation"]["known_digits"]
        precisions[key] = prec
        if len(values) != len(by_degree[key]):
            raise ValueError("reducer returned the wrong number of product classes")
        for i, value in zip(by_degree[key], values):
            coordinates[i] = value
    return coordinates, precisions


def verify_swaps(groups, pairs, coordinates, precisions):
    lookup = {(a.id, b.id): c for (a, b), c in zip(pairs, coordinates)}
    for (a, b), value in zip(pairs, coordinates):
        reverse = lookup[b.id, a.id]
        degree = a.s + b.s, a.t + b.t
        sign = (-1) ** ((a.stem * b.stem) % 2)
        for factor in groups.get(degree, {}).get("factors", []):
            modulus = int(factor["order"]) if factor["order"] else 3 ** precisions[degree]
            key = factor["id"]
            if (value.get(key, 0) - sign * reverse.get(key, 0)) % modulus:
                raise ArithmeticError(f"graded swap fails for {a.id}, {b.id} on chart factor {key}")


def sparse_json(mapping):
    return json.dumps({k: str(v) for k, v in mapping.items()}, separators=(",", ":"))


def product_rows(pairs, products, coords, precision, digits):
    for (a, b), terms, value in zip(pairs, products, coords):
        s, t = a.s + b.s, a.t + b.t
        row = (a.id, a.name, a.s, a.t, a.stem, b.id, b.name, b.s, b.t, b.stem, s, t, t-s,
               sparse_json({v["id"]: v["coefficient"] for v in terms}), sparse_json(value),
               "nonzero" if value else "zero", digits, precision[s,t], (-1)**((a.stem*b.stem) % 2), "true")
        yield row


def save_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=path.parent,
                                     prefix=".bp3-products-", delete=False) as stream:
        temporary = Path(stream.name)
        try:
            writer = csv.writer(stream)
            writer.writerow(FIELDS)
            writer.writerows(rows)
            stream.flush()
            os.link(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        root = args.run_dir.resolve()
        chart = checked_chart(root)
        bounds = chart["bounds"]
        t = bounds["max_internal_degree"] if args.max_degree is None else args.max_degree
        s = bounds["report_s_max"] if args.max_s is None else args.max_s
        if not 0 <= t <= bounds["max_internal_degree"] or not 0 <= s <= bounds["report_s_max"]:
            raise ValueError("requested range exceeds the saved additive chart")
        if args.max_stem is not None and args.max_stem < 0:
            raise ValueError("maximum stem must be nonnegative")
        suffix = f"-stem{args.max_stem}" if args.max_stem is not None else ""
        output = (args.output or root / "reports" / f"yoneda-products-t{t}-s{s}{suffix}.csv").resolve()
        if output.exists():
            raise ValueError(f"output already exists: {output}")
        binaries = [args.bin_dir.resolve() / name for name in ("bp3_lift", "bp3_inspect")]
        for binary in binaries:
            if not binary.is_file() or not os.access(binary, os.X_OK):
                raise ValueError(f"missing native executable: {binary}")
        groups, generators = select_inputs(chart, s, t, args.max_stem)
        pairs = pairs_in_range(generators, s, t, args.max_stem)
        if any(a.s + b.s >= bounds["resolution_length"] for a, b in pairs):
            raise ValueError("the saved resolution needs one outgoing level beyond each product's filtration")
        products = lift_products(root, binaries[0], bounds, pairs)
        coords, precision = reduce_targets(root, binaries[1], bounds, groups, pairs, products)
        verify_swaps(groups, pairs, coords, precision)
        digits = bounds["known_digits"]
        save_csv(output, product_rows(pairs, products, coords, precision, digits))
        for (a, b), terms, value in zip(pairs, products, coords):
            label = " + ".join(f"{c}*{key}" if c != 1 else key for key, c in value.items()) or "0"
            print(f"F_{a.id}({b.id}) = {format_cochain(terms, digits)}"
                  f"  =>  {label}  (s,t,stem)=({a.s+b.s},{a.t+b.t},{a.stem+b.stem})")
        print(f"{len(pairs)} verified ordered products; CSV: {output}")
    except (ArithmeticError, OSError, ValueError, KeyError, RuntimeError, TypeError) as exc:
        print(f"yoneda_products_bp3: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
