"""Check the filtration-two chart names against the low-index β-family list."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from bp3_greek_names import familiar_name


class BetaNamesTest(unittest.TestCase):
    def test_order_three_generators(self):
        # The literature specifies (i,j); the chart indexes by internal degree t.
        for i, j, label in [
            (1, 1, "β₁"), (2, 1, "β₂"),
            (3, 1, "β₃"), (3, 2, "β₃⁄₂"), (3, 3, "β₃⁄₃"),
            (4, 1, "β₄"), (5, 1, "β₅"),
            (6, 1, "β₆"), (6, 2, "β₆⁄₂"), (6, 3, "β₆⁄₃"),
            (9, 1, "β₉"), (9, 2, "β₉⁄₂"), (9, 4, "β₉⁄₄"),
            (9, 6, "β₉⁄₆"), (9, 7, "β₉⁄₇"), (9, 8, "β₉⁄₈"),
        ]:
            t = 16 * i - 4 * j
            with self.subTest(t=t):
                self.assertEqual(familiar_name(2, t, 3)["label"], label)
                self.assertIsNone(familiar_name(2, t, 9))

    def test_order_nine_generator_and_its_triple(self):
        annotation = familiar_name(2, 132, 9)
        self.assertEqual(annotation["label"], "β₉⁄₃,₂")
        self.assertIn("β₉⁄₃", annotation["explanation"])
        self.assertIsNone(familiar_name(2, 132, 3))

    def test_overlapping_bidegrees_and_unsupported_names(self):
        for t in (108, 124, 24):
            with self.subTest(t=t):
                self.assertIsNone(familiar_name(2, t, 3))


if __name__ == "__main__":
    unittest.main()
