"""Identify selected BP3 classes using known ANSS E2 results."""

from math import gcd


RAVENEL_EDGE = "https://www.sas.rochester.edu/mth/sites/doug-ravenel/mypapers/first.pdf"
GREEN_BOOK = "https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel3rd.pdf"
MILLER = "https://math.mit.edu/~hrm/papers/miller-thesis.pdf"
BELMONT_SHIMOMURA = "https://arxiv.org/html/2109.01059v2"
_SUBSCRIPTS = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
_SUPERSCRIPTS = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")

# Belmont–Shimomura §1 lists the β-family through index 9. Internal degree
# is t = 16i − 4j for β_{i/j}. At t = 108, β₇ and β₉⁄₉ coexist, and at
# t = 124, β₈ and β₉⁄₅ coexist. A bidegree lookup cannot pick those factors.
# β₁ is covered by the vanishing-edge formula below.
_BETA_GENERATORS = {
    (28, 3): "β₂", (36, 3): "β₃⁄₃", (40, 3): "β₃⁄₂", (44, 3): "β₃",
    (60, 3): "β₄", (76, 3): "β₅",
    (84, 3): "β₆⁄₃", (88, 3): "β₆⁄₂", (92, 3): "β₆",
    (112, 3): "β₉⁄₈", (116, 3): "β₉⁄₇", (120, 3): "β₉⁄₆",
    (128, 3): "β₉⁄₄", (132, 9): "β₉⁄₃,₂", (136, 3): "β₉⁄₂", (140, 3): "β₉",
}


def _annotation(label, kind, explanation, source_url, source_title):
    return dict(label=label, kind=kind, explanation=explanation,
                source_url=source_url, source_title=source_title)


def familiar_name(s, t, order):
    """Name a generator of a verified bidegree consisting of one cyclic group.

    Match the full order of the group as well as the bidegree. The names
    identify generators up to a unit and do not calibrate their coefficients.
    """
    if (s, t, order) == (0, 0, None):
        return _annotation("1", "unit", "The unit in sphere Ext.", RAVENEL_EDGE,
                           "Ravenel, The first Adams–Novikov differential for T(m), Theorem A")
    if s == 1 and t > 0 and t % 4 == 0:
        index = t // 4
        quotient, exponent = index, 1
        while quotient % 3 == 0:
            quotient //= 3
            exponent += 1
        if order == 3 ** exponent:
            subscript = str(index).translate(_SUBSCRIPTS)
            if exponent > 1:
                subscript += "⁄" + str(exponent).translate(_SUBSCRIPTS)
            return _annotation(f"α{subscript}", "Greek-letter class",
                               "Generator of the height-one cyclic group, up to a unit.",
                               GREEN_BOOK, "Ravenel, Green Book, Theorem 5.2.6")
    if s >= 2 and order == 3 and t == 6 * s - 2 * (s % 2):
        power = s // 2
        label = "β₁" + (str(power).translate(_SUPERSCRIPTS) if power > 1 else "")
        if s % 2:
            label = "α₁·" + label
        return _annotation(label, "Greek-letter class" if s == 2 else "decomposable",
                           "Generator at the vanishing edge of sphere ANSS E₂, up to a unit.",
                           RAVENEL_EDGE, "Ravenel, The first Adams–Novikov differential for T(m), Theorem 3")
    if s == 2 and (t, order) in _BETA_GENERATORS:
        explanation = "Generator of the indicated β-family bidegree, up to a unit."
        if (t, order) == (132, 9):
            explanation += " Its triple generates the order-three subgroup spanned by β₉⁄₃."
        return _annotation(_BETA_GENERATORS[t, order], "Greek-letter class", explanation,
                           BELMONT_SHIMOMURA + "#S1", "Belmont–Shimomura, Beta families, §1")
    if order != 3:
        return None
    miller_products = {(3, 32): "α₁·β₂", (4, 40): "β₁·β₂", (5, 44): "α₁·β₁·β₂"}
    if (s, t) in miller_products:
        return _annotation(miller_products[s, t], "decomposable",
                           "The published product generates this order-three group, up to a unit.",
                           MILLER, "Miller, thesis, Table II (p = 3)")
    if (s, t) == (3, 40):
        return _annotation("α₁·β₃⁄₃", "decomposable",
                           "The published product generates this order-three group, up to a unit.",
                           BELMONT_SHIMOMURA, "Belmont–Shimomura, Beta families, Theorem 5.1")
    if (s, t) == (4, 48):
        return _annotation("β₁·β₃⁄₃", "decomposable",
                           "Toda’s d₅ and the product rule give the nonzero target α₁·β₁⁴. "
                           "The product therefore generates this order-three E₂ group up to a unit.",
                           BELMONT_SHIMOMURA + "#S3", "Belmont–Shimomura, Beta families, Table 1; "
                           "Ravenel, The first Adams–Novikov differential for T(m), Theorem 3 (edge target)")
    return None


def chart_familiar_names(inspection, cohomology):
    """Return (primitive-dot names, E2-dot names), keyed by stable chart ID."""
    primitive_names, cohomology_names = {}, {}
    cycles = {(degree["s"], item["internal_t"], item["index"])
              for degree in inspection["cochains"] for item in degree["basis"]
              if item["cycle_check"]["status"] == "cycle_mod_precision"}

    for group in cohomology["groups"]:
        factors = group["factors"]
        if (group["status"] not in ("certified_unit", "certified_cyclic_decomposition")
                or len(factors) != 1):
            continue
        s, t = group["s"], group["internal_t"]
        factor = factors[0]
        order = None if factor["order"] is None else int(factor["order"])
        annotation = familiar_name(s, t, order)
        if annotation is None:
            continue
        cohomology_names[factor["id"]] = annotation
        for entry in group["primitive_basis_coordinates"]:
            index, coordinate = entry["index"], int(entry["coefficient"])
            if (s, t, index) not in cycles or not coordinate:
                continue
            if order is None:
                primitive_names[f"p{s}_{index}"] = dict(annotation, cohomology_id=factor["id"])
                continue
            multiple = gcd(coordinate, order)
            label = annotation["label"] if multiple == 1 else f"{multiple}·{annotation['label']}"
            explanation = (f"This cycle maps to {coordinate} times the displayed E₂ generator "
                           f"(coordinate modulo {order}). {annotation['explanation']} "
                           "The familiar name for the image is up to a unit.")
            primitive_names[f"p{s}_{index}"] = dict(annotation, label=label, explanation=explanation,
                                                      cohomology_id=factor["id"])
    return primitive_names, cohomology_names
