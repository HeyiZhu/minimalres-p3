"""Check coefficient notation against the original residue, term by term."""

from fractions import Fraction
from math import gcd
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from bp3_coefficients import balanced, coefficient_notation, display_coefficient


class CoefficientNotationTests(unittest.TestCase):
    def test_chart_examples(self):
        modulus = 3 ** 40
        examples = [
            (-5025168389743530571, 2 - 3 ** 39, 25, "(2 - 3^39)/25"),
            (648408824483036203, 7 + 3 ** 39, 25, "(7 + 3^39)/25"),
            (6078832729528464400, -1, 2, "-1/2"),
        ]
        for residue, numerator, denominator, expected in examples:
            with self.subTest(expected=expected):
                self.assertEqual((residue * denominator - numerator) % modulus, 0)
                self.assertEqual(coefficient_notation(residue, 40), expected)
                self.assertEqual(coefficient_notation(residue + modulus, 40), expected)
        for numerator, denominator in [(-220, 61), (110, 61), (715, 244)]:
            residue = numerator * pow(denominator, -1, modulus)
            fraction = Fraction(numerator, denominator)
            self.assertEqual(display_coefficient(residue, modulus), fraction)
            self.assertEqual(coefficient_notation(residue, 40), str(fraction))

    def test_explicit_power_and_plain_integer(self):
        self.assertEqual(coefficient_notation(-3 ** 38, 40), "-3^38")
        self.assertEqual(coefficient_notation(2 + 3 ** 36, 40), "(2 + 3^36)")
        self.assertEqual(coefficient_notation(123456, 40), "123456")
        self.assertEqual(coefficient_notation(3 ** 40 - 1, 40), "-1")
        self.assertEqual(coefficient_notation(2, 0), "0")
        with self.assertRaises(ValueError):
            coefficient_notation(2, -1)

    def test_full_fractions_at_small_precisions(self):
        for digits in range(1, 7):
            modulus = 3 ** digits
            for value in range(modulus):
                fraction = display_coefficient(value, modulus)
                self.assertIsInstance(fraction, Fraction)
                self.assertEqual(gcd(fraction.denominator, modulus), 1)
                self.assertEqual((value * fraction.denominator - fraction.numerator) % modulus, 0)
                self.assertLessEqual(len(str(fraction)), len(str(balanced(value, modulus))))
        self.assertEqual(coefficient_notation(2, 1), "-1")
        self.assertEqual(coefficient_notation(-40, 4), "1/2")
        self.assertEqual(coefficient_notation(13, 3), "13")


if __name__ == "__main__":
    unittest.main()
