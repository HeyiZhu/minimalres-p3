"""Express native product reductions in the cyclic generators of a saved chart."""

from bp3_coefficients import balanced
from bp3_local_linear import apply, diagonalize
from reduce_bp3 import dense_vector


def chart_coordinates(group, record, vectors, digits):
    """The first input vectors are the chart generators, followed by the products.

    Reducing both in the same native presentation calibrates signs and units,
    including changes of basis among several summands in one bidegree.
    """
    presentation = record["presentation"]
    precision = presentation["known_digits"]
    if (presentation["status"] != "presented_mod_precision" or
            presentation["input_digits"] != digits or not 1 <= precision <= digits <= 40):
        raise ValueError("target has no verified native presentation at the requested precision")
    basis = record["bases"]["current"]
    positions = {index: pos for pos, index in enumerate(basis)}
    factors = group["factors"] if group is not None else []
    if group is None:
        if basis:
            raise ValueError("chart omits a nonempty target primitive bidegree")
    elif ((record["s"], record["t"]) != (group["s"], group["internal_t"]) or
          group["status"] not in ("certified_unit", "certified_zero", "certified_cyclic_decomposition") or
          group["representative_digits"] != precision or group["basis_rank"] != len(basis)):
        raise ValueError("target chart bidegree or quotient precision disagrees with native presentation")

    exponents = [f["annihilator_exponent"] for f in presentation["cyclic_factors"]]
    surviving = [j for j, e in enumerate(exponents) if e != 0]
    native_orders = [None if exponents[j] is None else 3**exponents[j] for j in surviving]
    chart_orders = [None if f["order"] is None else int(f["order"]) for f in factors]
    if sorted(q or 0 for q in native_orders) != sorted(q or 0 for q in chart_orders):
        raise ValueError("chart and native reduction give different target summands")

    modulus = 3**precision
    native_moduli = [q or modulus for q in native_orders]
    chart_moduli = [q or modulus for q in chart_orders]
    if len(record["reductions"]) != len(vectors) or len(vectors) < len(factors):
        raise ValueError("wrong number of calibration or product vectors")
    normals = []
    for j, (terms, result) in enumerate(zip(vectors, record["reductions"])):
        dense = dense_vector(terms, positions)
        if j < len(factors) and dense != dense_vector(factors[j]["representative"], positions):
            raise ValueError("target coordinate calibration did not use the saved chart representative")
        check = result["cycle_check"]
        if (result["identity_verified"] is not True or result["known_digits"] != precision or
                result["input_digits"] != digits or check["status"] != "cycle_mod_precision" or
                check["known_digits"] != digits or any(map(int, result["residual"])) or
                [balanced(v, 3**digits) for v in dense] != list(map(int, result["input"]))):
            raise ValueError("unverified or mismatched native product reduction")
        normal = list(map(int, result["normal_coordinates"]))
        if (len(normal) != len(exponents) or any(x for x, e in zip(normal, exponents) if e == 0) or
                result["status"] != ("reduced_mod_precision" if any(normal) else "zero_mod_precision")):
            raise ValueError("invalid native product coordinates")
        normals.append(tuple(normal[i] % q for i, q in zip(surviving, native_moduli)))

    rank = len(factors)
    if not rank:
        return [{} for _ in vectors]
    columns = normals[:rank]
    for column, order in zip(columns, chart_moduli):
        if any(order * v % q for v, q in zip(column, native_moduli)):
            raise ValueError("chart generator fails its claimed order in the native target")

    # On G/3G the two generating sets must give an invertible square matrix.
    # Invert the same matrix over Z/(3^M), then reduce each chart coordinate
    # modulo its own summand order. R A V = I means A^{-1} = V R.
    form = diagonalize(columns, rank, precision)
    if form.valuations != (0,) * rank:
        raise ValueError("saved chart representatives do not generate the native target")
    products = []
    for normal in normals[rank:]:
        transformed = apply(form.codomain_coordinates, normal, modulus, rank)
        lifted = apply(form.domain_basis, transformed, modulus, rank)
        chart = [v % q for v, q in zip(lifted, chart_moduli)]
        recovered = apply(columns, chart, modulus, rank)
        if any((v - expected) % q for v, expected, q in zip(recovered, normal, native_moduli)):
            raise ArithmeticError("chart coordinates do not recover the reduced product")
        products.append({factor["id"]: (balanced(v, modulus) if order is None else v)
                         for factor, order, v in zip(factors, chart_orders, chart) if v})
    return products
