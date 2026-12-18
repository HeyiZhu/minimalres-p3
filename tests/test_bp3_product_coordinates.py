"""Products must be expressed in the saved chart's chosen cyclic basis."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from bp3_local_reduce import LocalReducer
from bp3_product_coordinates import chart_coordinates


class ChartCoordinatesTests(unittest.TestCase):
    def convert(self, x, y, product):
        # Native coordinates in Z/3 + Z/9. x and y use a different basis.
        reducer = LocalReducer(((3, 0), (0, 9)), ((), ()), 2, 0, 5)
        vectors = [[{"index": j, "coefficient": str(c)} for j, c in enumerate(v) if c]
                   for v in (x, y, product)]
        factors = [{"id": name, "order": order, "representative": v}
                   for name, order, v in zip(("x", "y"), ("3", "9"), vectors)]
        group = {"s": 2, "internal_t": 60, "basis_rank": 2, "representative_digits": 5,
                 "status": "certified_cyclic_decomposition", "factors": factors}
        record = {"s": 2, "t": 60, "bases": {"current": [0, 1]},
                  "presentation": reducer.presentation(),
                  "reductions": [reducer.reduce(v) for v in (x, y, product)]}
        return chart_coordinates(group, record, vectors, 5)

    def test_mixed_orders_change_of_basis(self):
        self.assertEqual(self.convert((2, 3), (1, 2), (0, 4)), [{"x": 2, "y": 8}])
        self.assertEqual(self.convert((2, 3), (1, 2), (9, 18)), [{}])

    def test_chart_basis_must_have_claimed_orders_and_generate(self):
        with self.assertRaisesRegex(ValueError, "order"):
            self.convert((2, 1), (1, 2), (0, 4))
        with self.assertRaisesRegex(ValueError, "generate"):
            self.convert((0, 3), (1, 2), (0, 4))


if __name__ == "__main__":
    unittest.main()
