"""Additive sphere ANSS E2 data from the adjacent primitive differentials.

The visible ranks are lower bounds for the exact ranks. With exact d²=0,
their sum cannot exceed the middle rank, so saturation fixes both. The
exact outgoing kernel is saturated and the lower precision projection of
the high precision cycles is its reduction. If every incoming Smith
direction is visible at that lower precision, its nonunit invariant
factors give the exact finite summands, with no hidden free factor.
"""

from collections import Counter
from math import gcd

from bp3_local_linear import valuation
from reduce_bp3 import local_reducer


def _terms(vector, basis):
    return [{"index": item["index"], "coefficient": str(value)}
            for value, item in zip(vector, basis) if int(value)]


def _balanced(value, modulus):
    return value if value <= modulus // 2 else value - modulus


def _rank_one_representative(reducer, basis, factor_index, exponent, fallback):
    order = 3 ** exponent
    candidates = []
    basis_coordinates = []
    for position, item in enumerate(basis):
        # d of a standard basis vector is precisely its saved matrix column.
        if any(reducer.outgoing[position]):
            continue
        vector = tuple(int(entry == position) for entry in range(len(basis)))
        result = reducer.reduce(vector)
        if result["status"] == "reduced_mod_precision":
            coefficient = int(result["normal_coordinates"][factor_index])
            basis_coordinates.append((item["index"], coefficient))
            if coefficient % 3:
                candidates.append((vector, coefficient))

    if not candidates:
        for column in reducer.incoming:
            if not any(column):
                continue
            common_valuation = min(valuation(value) for value in column if value)
            if not common_valuation:
                continue
            power = 3 ** common_valuation
            vector = tuple(_balanced(value, reducer.input_modulus) // power for value in column)
            if next(value for value in vector if value) < 0:
                vector = tuple(-value for value in vector)
            result = reducer.reduce(vector)
            if result["status"] == "reduced_mod_precision":
                coefficient = int(result["normal_coordinates"][factor_index])
                if coefficient % 3:
                    candidates.append((vector, coefficient))

    vector, coefficient = min(candidates or [(tuple(map(int, fallback)), 1)], key=lambda entry: (
        sum(value != 0 for value in entry[0]), sum(abs(value) for value in entry[0]),
    ))
    # Write the displayed vector as u*v over the integers, keeping every
    # factor of 3 in v. Since u is a unit, [v] has the same finite order.
    # Only the common scalar u can now be reduced modulo that order.
    content = gcd(*vector)
    unit = content // 3 ** valuation(content)
    scalar = _balanced(unit % order, order)
    if scalar != unit:
        compact = tuple(scalar * (entry // unit) for entry in vector)
        result = reducer.reduce(compact)
        if (result["status"] != "reduced_mod_precision" or not result["identity_verified"]
                or int(result["normal_coordinates"][factor_index]) != coefficient):
            raise ArithmeticError("scaled representative failed its cycle or class coordinate check")
        vector = compact
    change = pow(coefficient, -1, order)
    coordinates = [{"index": index, "coefficient": str(value * change % order)}
                   for index, value in basis_coordinates]
    return vector, coordinates


def _group(data, s, t):
    reducer, basis = local_reducer(data, s, t)
    status = reducer.status
    group = {"s": s, "internal_t": t, "stem": t - s, "status": status,
             "basis_rank": len(basis["current"]), "incoming_rank": None, "outgoing_rank": None,
             "representative_digits": None, "factors": [], "primitive_basis_coordinates": []}
    if status != "presented_mod_precision":
        return group

    incoming_rank = len(reducer.incoming_form.valuations)
    outgoing_rank = reducer.pivot_count
    representative_digits = reducer.known_digits
    group.update(incoming_rank=incoming_rank, outgoing_rank=outgoing_rank,
                 representative_digits=representative_digits)

    if (s, t) == (0, 0) and group["basis_rank"] == 1 and not basis["outgoing"]:
        first = next(block for block in data["cochains"] if block["s"] == 0)
        unit_basis = next(item for item in first["basis"] if item["internal_t"] == 0)
        if unit_basis["gen_pos"] == 0 and not any(unit_basis["monomial_exponents"]):
            group.update(status="certified_unit", factors=[{
                "id": "e0_0_0", "order": None, "annihilator_exponent": None,
                "representative": _terms([1], basis["current"]), "boundary_preimage": None,
                "cycle_known_digits": reducer.input_digits,
                "representative_digits": representative_digits,
            }], primitive_basis_coordinates=_terms([1], basis["current"]))
            return group

    if incoming_rank + outgoing_rank != group["basis_rank"]:
        group["status"] = "unresolved_rank_not_saturated"
        return group

    factors = reducer.torsion_factors()
    group["status"] = "certified_cyclic_decomposition" if factors else "certified_zero"
    for ordinal, (index, factor) in enumerate(factors):
        exponent = factor["annihilator_exponent"]
        order = 3 ** exponent
        vector, preimage = factor["cochain"], factor["preimage"]
        if len(factors) == 1:
            vector, coordinates = _rank_one_representative(reducer, basis["current"], index,
                                                           exponent, vector)
            group["primitive_basis_coordinates"] = coordinates
            result = reducer.reduce(tuple(order * value for value in vector))
            if result["status"] != "zero_mod_precision" or not result["identity_verified"]:
                raise ArithmeticError("chosen generator lacks a verified annihilator witness")
            preimage = result["preimage"]
        group["factors"].append({
            "id": f"e{s}_{t}_{ordinal}", "order": str(order), "annihilator_exponent": exponent,
            "representative": _terms(vector, basis["current"]),
            "boundary_preimage": _terms(preimage, basis["incoming"]),
            "cycle_known_digits": reducer.input_digits, "representative_digits": representative_digits,
        })
    return group


def cohomology_data(data):
    """Compute groups for a checked version-1 sphere inspection in its display range.

    Certification is conditional on the primitive matrices coming from an
    exact cofree sphere resolution. Sparse representative terms are residues
    of liftable cycles and their boundary witnesses hold at the stated
    representative precision. A missing map or insufficient rank evidence
    leaves a bidegree unresolved. Zero middle modules are implicit zeros.
    """
    bounds = data["bounds"]
    verification = data["verification"]
    chain_check = verification["chain_check"]
    if ((data["schema_version"], data["prime"]) != (1, 3)
            or verification["saved_maps_match_reconstruction"] is not True
            or chain_check["status"] != "verified_modulo"
            or chain_check["known_digits"] != bounds["known_digits"]):
        raise ValueError("expected a verified BP3 primitive complex")

    groups = [_group(data, row["s"], t)
              for row in data["cochains"] if row["s"] <= bounds["report_s_max"]
              for t in sorted({item["internal_t"] for item in row["basis"]})]
    counts = Counter(group["status"] for group in groups)
    result = {
        "schema_version": 1, "prime": 3, "bounds": bounds, "groups": groups,
        "scope": "Sphere ANSS E2 cohomology, conditional on the exact saved sphere resolution; "
                 "empty middle cochain modules are implicit zeros.",
        "summary": {
            "status_counts": dict(sorted(counts.items())),
            "plotted_summands": sum(len(group["factors"]) for group in groups),
            "unresolved_bidegrees": sum(count for status, count in counts.items()
                                        if status.startswith("unresolved_")),
        },
    }
    if data.get("bockstein_tables") and not any(
            table["entries"] for table in data["bockstein_tables"]):
        result["representative_basis"] = (
            "Representatives computed from the saved primitive differential matrices alone. "
            "In a cyclic group, a single primitive basis vector or a divided incoming "
            "boundary can replace the Smith representative. A common unit scalar is "
            "reduced modulo the summand order. The representative and its annihilator "
            "witness are verified at the stated precisions."
        )
    return result
