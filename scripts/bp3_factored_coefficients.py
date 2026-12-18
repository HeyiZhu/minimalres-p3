"""Shorten a cochain display by extracting one unit at the saved precision."""

from itertools import islice
from math import lcm

from bp3_coefficients import balanced, coefficient_notation, display_coefficient


def _integer_ratios(values, anchor, modulus):
    """Clear small rational ratios to produce an integer vector and its unit."""
    inverse = pow(anchor, -1, modulus)
    denominator = 1
    ratios = []
    for value in values:
        ratio = display_coefficient(value * inverse, modulus)
        if abs(ratio.numerator) > 10**6 or ratio.denominator > 10**6:
            return None
        denominator = lcm(denominator, ratio.denominator)
        if denominator > 10**6:
            return None
        ratios.append(ratio)
    integers = tuple(r.numerator * (denominator // r.denominator) for r in ratios)
    if max(map(abs, integers)) > 10**6:
        return None
    unit = balanced(anchor * pow(denominator, -1, modulus), modulus)
    if any((unit * n - value) % modulus for n, value in zip(integers, values)):
        return None
    return unit, integers


def factored_notation(terms, digits):
    """Return an exact common-unit display when it saves substantial space."""
    if digits < 0:
        raise ValueError("coefficient precision must be nonnegative")
    if len(terms) < 2 or digits == 0:
        return None
    modulus = 3**digits
    values = [balanced(int(term["coefficient"]), modulus) for term in terms]
    if max(map(abs, values)) < 1000:
        return None

    # Changing the anchor can expose a shorter ratio denominator. Four attempts
    # keep the display work bounded even in high-rank cochain groups.
    candidates = []
    for anchor in islice((value for value in values if value % 3), 4):
        result = _integer_ratios(values, anchor, modulus)
        if result is not None:
            candidates.append(result)
        # Keep the anchor itself as a possible factor. Its ratios can have
        # short exact spellings even when one of them needs a top-digit term.
        inverse = pow(anchor, -1, modulus)
        ratios = tuple(balanced(value * inverse, modulus) for value in values)
        candidates.append((anchor, ratios))

    best = None
    best_length = None
    for unit, coordinates in candidates:
        unit_text = min((str(unit), coefficient_notation(unit, digits)), key=len)
        shown = []
        length = len(unit_text) + 3  # multiplication and enclosing parentheses
        for term, value, n in zip(terms, values, coordinates):
            if (unit * n - value) % modulus:
                raise ArithmeticError("unit factorization changed a cochain coordinate")
            coefficient = str(n)
            display = coefficient_notation(n, digits)
            entry = {"index": term["index"], "coefficient": coefficient}
            if display != coefficient:
                entry["display_coefficient"] = display
            shown.append(entry)
            length += len(display)
        if best_length is None or length < best_length:
            best = {"unit": unit_text, "terms": shown}
            best_length = length
    if best is None:
        return None
    expanded_length = sum(len(term.get("display_coefficient") or coefficient_notation(v, digits))
                          for term, v in zip(terms, values))
    if expanded_length - best_length < 7 or 5 * best_length > 4 * expanded_length:
        return None
    return best
