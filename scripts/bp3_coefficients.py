"""Readable coefficients in Z/(3^N), retaining the full recorded precision."""

from fractions import Fraction
from math import gcd, isqrt


def balanced(value, modulus):
    value %= modulus
    return value if value <= modulus // 2 else value - modulus


def _reconstruct(value, modulus):
    """Find n/d with |n|, d <= sqrt((modulus-1)/2), or return None."""
    # At every Euclidean step, b = d*value modulo modulus. Two reduced
    # fractions inside this box with the same residue have equal cross-products.
    bound = isqrt((modulus - 1) // 2)
    a, b = modulus, value % modulus
    c, d = 0, 1
    while b > bound:
        quotient, remainder = divmod(a, b)
        a, b = b, remainder
        c, d = d, c - quotient * d
    if (abs(d) <= bound and gcd(d, modulus) == 1 and gcd(b, d) == 1
            and (value * d - b) % modulus == 0):
        return Fraction(b, d)
    return None


def display_coefficient(value, modulus):
    """Return the shorter of the balanced integer and a verified fraction."""
    integer = Fraction(balanced(value, modulus))
    fraction = _reconstruct(value, modulus)
    # A small fraction such as -1/2 is clearer than a four-digit integer
    # even when its minus sign makes the two strings equally long.
    if fraction is not None:
        size, integer_size = len(str(fraction)), len(str(integer))
        small_fraction = max(abs(fraction.numerator), fraction.denominator) <= 64
        if size < integer_size or (size == integer_size and small_fraction):
            return fraction
    return integer


def coefficient_notation(value, digits):
    """Spell one residue modulo 3**digits, retaining any high-digit correction."""
    if digits < 0:
        raise ValueError("coefficient precision must be nonnegative")
    modulus = 3 ** digits
    best = str(display_coefficient(value, modulus))
    best_length = len(best)
    for exponent in range(digits - 1, max(0, digits - 5), -1):
        power = 3 ** exponent
        fraction = _reconstruct(value, power)
        if fraction is None:
            continue
        numerator, denominator = fraction.as_integer_ratio()
        # Recover the missing digits in the numerator, at the original
        # precision. A fraction recovered at lower precision alone is unsafe.
        correction = balanced(denominator * value - numerator, modulus)
        multiplier, remainder = divmod(correction, power)
        if remainder or not multiplier:
            continue
        if (numerator + multiplier * power - denominator * value) % modulus:
            continue
        coefficient = "" if abs(multiplier) == 1 else f"{abs(multiplier)}*"
        high_term = f"{coefficient}3^{exponent}"
        if numerator:
            sign = "-" if multiplier < 0 else "+"
            expression = f"({numerator} {sign} {high_term})"
        else:
            expression = ("-" if multiplier < 0 else "") + high_term
        if denominator != 1:
            expression += f"/{denominator}"
        length = len(expression.replace(" ", ""))
        if length < best_length:
            best, best_length = expression, length
    return best
