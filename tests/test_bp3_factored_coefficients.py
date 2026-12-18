"""Check exact arithmetic and readability of optional common-unit displays."""

import ast
from fractions import Fraction
import operator
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from bp3_factored_coefficients import factored_notation


def e3_48_0():
    return [{"index": i, "coefficient": str(a)} for i, a in (
        (13, -712357960109114129), (14, 2154172992134307043),
        (820, -5698120241229131960), (1446, -59926545571924268))]


def residue(formula, modulus):
    """Independently evaluate the chart's displayed arithmetic in Z/(3^N)."""
    binary = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul,
              ast.Div: operator.truediv}

    def evaluate(node):
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return Fraction(node.value)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -evaluate(node.operand)
        if isinstance(node, ast.BinOp) and type(node.op) in binary:
            return binary[type(node.op)](evaluate(node.left), evaluate(node.right))
        if (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow)
                and isinstance(node.right, ast.Constant) and type(node.right.value) is int):
            return evaluate(node.left) ** node.right.value
        raise ValueError(f"unexpected coefficient syntax in {formula}")

    value = evaluate(ast.parse(formula.replace("^", "**"), mode="eval").body)
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


class FactoredNotationTest(unittest.TestCase):
    def assert_exact_at(self, terms, digits):
        factored = factored_notation(terms, digits)
        self.assertIsNotNone(factored)
        modulus = 3**digits
        unit = residue(factored["unit"], modulus)
        self.assertNotEqual(unit % 3, 0)
        self.assertEqual([t["index"] for t in factored["terms"]], [t["index"] for t in terms])
        for original, inner in zip(terms, factored["terms"]):
            value = int(inner["coefficient"]) % modulus
            shown = residue(inner.get("display_coefficient", inner["coefficient"]), modulus)
            self.assertEqual(shown, value)
            self.assertEqual(unit * shown % modulus, int(original["coefficient"]) % modulus)
        return factored

    def test_exact_cochain_at_cycle_precision(self):
        original = e3_48_0()
        factored = factored_notation(original, 40)
        self.assertEqual(factored["unit"], "-3575782396698164393")
        self.assertEqual([int(t["coefficient"]) for t in factored["terms"]],
                         [1792, 5572, 14812, -38369])
        self.assertEqual([t["index"] for t in original], [t["index"] for t in factored["terms"]])
        for saved, shown in zip(original, factored["terms"]):
            coefficient = int(factored["unit"]) * int(shown["coefficient"])
            self.assertEqual((coefficient - int(saved["coefficient"])) % (3**40), 0)
        self.assertEqual(original, e3_48_0())

    def test_one_changed_high_digit_survives_factoring(self):
        terms = e3_48_0()
        terms[2]["coefficient"] = str(int(terms[2]["coefficient"]) + 3**39)
        self.assert_exact_at(terms, 39)
        self.assert_exact_at(terms, 40)

    def test_short_two_term_vector_with_high_digit_in_unit(self):
        modulus = 3**40
        unit = (1 - 3**39) * pow(10, -1, modulus) % modulus
        terms = [{"index": i, "coefficient": str((unit * x) % modulus)}
                 for i, x in ((101, 32), (4, -23))]
        factored = self.assert_exact_at(terms, 40)
        self.assertEqual([abs(int(t["coefficient"])) for t in factored["terms"]], [32, 23])
        self.assertIn("3^39", factored["unit"])

    def test_four_terms_with_one_corrected_ratio(self):
        values = [1885450782219853819, 556797399592104835,
                  -1665072492947632130, -7714156929902222]
        for sign in (1, -1):
            with self.subTest(sign=sign):
                terms = [{"index": i, "coefficient": str(sign * x)} for i, x in enumerate(values)]
                factored = self.assert_exact_at(terms, 40)
                self.assertTrue(any("3^39" in t.get("display_coefficient", "")
                                    for t in factored["terms"]))

    def test_prefer_existing_short_fractions(self):
        modulus = 3**40
        terms = [{"index": i, "coefficient": str(n * pow(2, -1, modulus) % modulus)}
                 for i, n in enumerate((5, -8, 13, 25))]
        self.assertIsNone(factored_notation(terms, 40))

    def test_no_candidate(self):
        terms = e3_48_0()
        self.assertIsNone(factored_notation([], 40))
        self.assertIsNone(factored_notation(terms[:1], 40))
        self.assertIsNone(factored_notation(terms, 0))
        for term in terms:
            term["coefficient"] = str(3 * int(term["coefficient"]))
        self.assertIsNone(factored_notation(terms, 40))


if __name__ == "__main__":
    unittest.main()
