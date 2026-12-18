#!/usr/bin/env python3
"""Compare native local reductions to the Python reference on saved runs."""

import argparse
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from reduce_bp3 import load_inspection, local_reducer


def equal(actual, expected, context):
    if actual == expected:
        return
    if isinstance(actual, dict) and isinstance(expected, dict) and actual.keys() == expected.keys():
        for key in expected:
            equal(actual[key], expected[key], f"{context}.{key}")
    if isinstance(actual, list) and isinstance(expected, list) and len(actual) == len(expected):
        for i, (a, e) in enumerate(zip(actual, expected)):
            equal(a, e, f"{context}[{i}]")
    raise AssertionError(f"{context}: expected {expected!r}, got {actual!r}")


def scale(vector, coefficient):
    return tuple(coefficient * int(value) for value in vector)


def vectors_for(reducer):
    """Exercise every primitive basis vector, boundary, and cyclic factor."""
    yield (0,) * reducer.size
    for i in range(reducer.size):
        yield tuple(int(i == j) for j in range(reducer.size))
    yield from reducer.incoming or ()
    presentation = reducer.presentation()
    for generator in presentation["generators"]:
        yield scale(generator["cochain"], 1)
    for factor in presentation["cyclic_factors"]:
        representative = factor["cochain"]
        yield scale(representative, 1)
        exponent = factor["annihilator_exponent"]
        if exponent is not None:
            yield scale(representative, 3 ** exponent)
            if exponent:
                yield scale(representative, 3 ** (exponent - 1))
    if presentation["generators"] and reducer.incoming:
        cycle = presentation["generators"][0]["cochain"]
        yield tuple(-int(z) + 10 * b for z, b in zip(cycle, reducer.incoming[0]))


def check_degree_twelve(reducer):
    presentation = reducer.presentation()
    equal([g["cochain"] for g in presentation["generators"]], [["1", "3"]], "degree-12 cycle")
    equal([r["coefficients"] for r in presentation["relations"]], [["9"]], "degree-12 relation")
    equal([g["annihilator_exponent"] for g in presentation["cyclic_factors"]], [2], "degree-12 order")
    equal(presentation["known_digits"], reducer.input_digits - 1, "degree-12 precision")
    for multiple, coordinates, witness in ((1, ["1"], ["0"]), (3, ["3"], ["0"]),
                                          (9, ["0"], ["1"]), (10, ["1"], ["1"])):
        result = reducer.reduce((multiple, 3 * multiple))
        equal(result["coordinates"], coordinates, f"degree-12 {multiple}z coordinate")
        equal(result["preimage"], witness, f"degree-12 {multiple}z witness")
    pseudo = reducer.reduce((1, -6))
    equal(pseudo["cycle_check"]["residual"], ["27"], "degree-12 pseudo-cycle residual")
    equal(pseudo["identity_verified"], False, "degree-12 pseudo-cycle rejection")


def queries_for(data, require_degree_twelve):
    bounds = data["bounds"]
    digits = bounds["known_digits"]
    found_degree_twelve = False
    for s in range(bounds["resolution_length"] + 1):
        for t in range(bounds["max_internal_degree"] + 1):
            reducer, bases = local_reducer(data, s, t)
            vectors = list(vectors_for(reducer))
            degree_twelve = (s, t) == (1, 12) and digits >= 4 and (
                reducer.incoming == ((9, 27),) and reducer.outgoing == ((9,), (3 ** digits - 3,))
            )
            if degree_twelve:
                found_degree_twelve = True
                check_degree_twelve(reducer)
                huge = 3 ** (2 * digits) + 10
                vectors.extend([(10, 30), (1, -6), (-10, -30), (huge, 3 * huge),
                                (-huge, -3 * huge), (0, 3 ** (digits - 1))])
            yield query(s, t, -1, reducer, bases, vectors)

            if degree_twelve:
                for lower in sorted({1, 2, 3, 8, digits - 1}):
                    if lower >= digits:
                        continue
                    local, lower_bases = local_reducer(data, s, t, digits=lower)
                    vectors = [(10, 30), (9, 27), (1, -6), (0, 3 ** (lower - 1))]
                    yield query(s, t, lower, local, lower_bases, vectors)
    if require_degree_twelve and not found_degree_twelve:
        raise ValueError("small run lacks the expected degree-12 example")


def query(s, t, digits, reducer, bases, vectors):
    vectors = list(dict.fromkeys(vectors))
    presentation = reducer.presentation()
    reductions = [reducer.reduce(v) for v in vectors]
    if digits == -1 and presentation["status"] == "presented_mod_precision":
        by_vector = dict(zip(vectors, reductions))
        for boundary in reducer.incoming:
            equal(by_vector[boundary]["status"], "zero_mod_precision", "incoming boundary")
        for factor in presentation["cyclic_factors"]:
            cochain = factor["cochain"]
            exponent = factor["annihilator_exponent"]
            if exponent is not None:
                equal(by_vector[scale(cochain, 3 ** exponent)]["status"],
                      "zero_mod_precision", "annihilator")
                if exponent:
                    equal(by_vector[scale(cochain, 3 ** (exponent - 1))]["status"],
                          "reduced_mod_precision", "minimal annihilator")
    expected = {
        "s": s, "t": t,
        "bases": {key: [item["index"] for item in items] for key, items in bases.items()},
        "presentation": presentation,
        "reductions": reductions,
    }
    return digits, vectors, expected


def combine(columns, coefficients, size):
    return [sum(int(c) * int(column[i]) for column, c in zip(columns, coefficients))
            for i in range(size)]


def columns_at(maps, s, source, target):
    positions = {index: i for i, index in enumerate(target)}
    columns = []
    for index in source:
        column = [0] * len(target)
        for term in maps[s][index]:
            column[positions[term["index"]]] = int(term["coefficient"])
        columns.append(column)
    return columns


def check_witnesses(native, vectors, maps, context):
    s = native["s"]
    bases = native["bases"]
    size = len(bases["current"])
    incoming = (columns_at(maps, s - 1, bases["incoming"], bases["current"])
                if s - 1 in maps else [])
    outgoing = (columns_at(maps, s, bases["current"], bases["outgoing"]) if s in maps else None)
    presentation = native["presentation"]
    cycles = [g["cochain"] for g in presentation["generators"]]
    factors = [g["cochain"] for g in presentation["cyclic_factors"]]

    def congruent(left, right, digits, label):
        equal(len(left), len(right), f"{context} {label} dimension")
        equal([(int(a) - int(b)) % 3 ** digits for a, b in zip(left, right)],
              [0] * len(right), f"{context} {label}")

    def cycle_check(cochain, check):
        if outgoing is not None:
            actual = combine(outgoing, cochain, len(bases["outgoing"]))
            congruent(actual, check["residual"], check["known_digits"], "cycle residual")

    for record in presentation["generators"] + presentation["cyclic_factors"]:
        cycle_check(record["cochain"], record["cycle_check"])
    for relation in presentation["relations"]:
        left = combine(cycles, relation["coefficients"], size)
        right = combine(incoming, relation["preimage"], size)
        congruent(left, right, relation["known_digits"], "relation witness")
    for factor in presentation["cyclic_factors"]:
        exponent = factor["annihilator_exponent"]
        if exponent is not None:
            left = scale(factor["cochain"], 3 ** exponent)
            right = combine(incoming, factor["preimage"], size)
            congruent(left, right, factor["known_digits"], "annihilator witness")
    for vector, result in zip(vectors, native["reductions"]):
        cycle_check(vector, result["cycle_check"])
        if result["identity_verified"]:
            reduced = combine(cycles, result["coordinates"], size)
            normal = combine(factors, result["normal_coordinates"], size)
            boundary = combine(incoming, result["preimage"], size)
            digits = result["known_digits"]
            congruent(normal, reduced, digits, "normal coordinates")
            congruent(vector, [x + y for x, y in zip(reduced, boundary)], digits, "reduction witness")


def check_run(run, binary, require_degree_twelve=False):
    from reduce_bp3 import native_queries

    data, _ = load_inspection(run)
    queries = list(queries_for(data, require_degree_twelve))
    native_inputs = []
    for digits, vectors, result in queries:
        indices = result["bases"]["current"]
        terms = [[(i, c) for i, c in zip(indices, vector) if c] for vector in vectors]
        native_inputs.append((result["s"], result["t"], digits, terms))
    results = native_queries(run, binary, data, native_inputs)

    maps = {block["source_s"]: {row["source_index"]: row["terms"] for row in block["rows"]}
            for block in data["differentials"]}
    equal(len(results), len(queries), f"{run.name} query count")
    for actual, (digits, vectors, expected) in zip(results, queries):
        context = f"{run.name}, (s,t)=({expected['s']},{expected['t']}), digits={digits}"
        equal(actual, expected, context)
        check_witnesses(actual, vectors, maps, context)
    reductions = sum(len(vectors) for _, vectors, _ in queries)
    print(f"{run.name}: {len(queries)} queries and {reductions} reductions agree")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin-dir", required=True, type=Path)
    parser.add_argument("--small-run", type=Path, help="saved run containing the degree-12 example")
    parser.add_argument("--wide-run", type=Path, help="saved degree-50 run")
    parser.add_argument("--run", type=Path, action="append", default=[], help="additional saved run")
    args = parser.parse_args(argv)
    runs = [(run, False) for run in args.run]
    if args.small_run:
        runs.append((args.small_run, True))
    if args.wide_run:
        runs.append((args.wide_run, False))
    if not runs:
        parser.error("specify at least one saved run")
    try:
        for run, require_degree_twelve in runs:
            check_run(run.resolve(), (args.bin_dir / "bp3_inspect").resolve(), require_degree_twelve)
    except (AssertionError, ArithmeticError, KeyError, OSError, RuntimeError, TypeError, ValueError,
            subprocess.TimeoutExpired) as exc:
        print(f"test_bp3_native_reducer: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
