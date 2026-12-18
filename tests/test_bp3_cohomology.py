"""Check additive E2 export and its finite precision boundary."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from bp3_cohomology import cohomology_data
from reduce_bp3 import local_reducer


def inspection(basis_degrees, differentials, digits=40):
    length = len(basis_degrees) - 1
    return {
        "schema_version": 1,
        "prime": 3,
        "bounds": {"resolution_length": length, "report_s_max": length - 1,
                   "max_internal_degree": 12, "known_digits": digits,
                   "bockstein_cutoffs": [0] * length},
        "verification": {"saved_maps_match_reconstruction": True,
                         "chain_check": {"status": "verified_modulo", "known_digits": digits}},
        "cochains": [{"s": s, "differential_available": s in differentials,
                     "basis": [{"index": index, "label": f"[{s}-{index}]", "internal_t": t,
                                "gen_pos": index, "monomial_exponents": []}
                               for index, t in enumerate(degrees)]}
                     for s, degrees in enumerate(basis_degrees)],
        "differentials": [
            {"source_s": s, "target_s": s + 1,
             "rows": [{"source_index": index,
                       "terms": [{"index": target, "coefficient": str(value)}
                                 for target, value in enumerate(column) if value]}
                      for index, column in enumerate(columns)]}
            for s, columns in differentials.items()
        ],
    }


def group_at(result, s, t):
    return next(group for group in result["groups"] if (group["s"], group["internal_t"]) == (s, t))


class CohomologyExportTests(unittest.TestCase):
    def test_common_unit_in_beta_two_representative(self):
        # Adjacent primitive maps at (s,t)=(2,28) in the sphere run.
        incoming = ((-405, 0, -2430, 3645), (137, 9, 804, -1215),
                    (9, 0, 54, -81), (-4, -3, -18, 30))
        outgoing = ((12, -54), (-4, 16), (-2, 6), (0, -2))
        data = inspection(((), (28,) * 4, (28,) * 4, (28, 28)),
                          {0: (), 1: incoming, 2: outgoing})
        data["bounds"]["max_internal_degree"] = 28
        group = group_at(cohomology_data(data), 2, 28)
        factor, = group["factors"]
        self.assertEqual(factor["order"], "3")
        self.assertEqual(factor["representative"], [
            {"index": 1, "coefficient": "-1"}, {"index": 2, "coefficient": "2"},
            {"index": 3, "coefficient": "-2"},
        ])
        compact = (0, -1, 2, -2)
        modulus = 3 ** factor["representative_digits"]
        witness = {term["index"]: int(term["coefficient"]) for term in factor["boundary_preimage"]}
        boundary = [sum(value * incoming[i][j] for i, value in witness.items()) for j in range(4)]
        self.assertTrue(all((x - 3*y) % modulus == 0 for x, y in zip(boundary, compact)))
        reducer, _ = local_reducer(data, 2, 28)
        smith = (0, 946582225522680587, -1893164451045361174, 1893164451045361174)
        difference = tuple(x - y for x, y in zip(smith, compact))
        self.assertEqual(reducer.reduce(difference)["status"], "zero_mod_precision")

    def test_cycle_from_two_noncycles(self):
        data = inspection(((12,), (12, 12), (12,), ()),
                          {0: ((9, 27),), 1: ((9,), (-3,)), 2: ((),)})
        result = cohomology_data(data)
        group = group_at(result, 1, 12)
        self.assertEqual(group["status"], "certified_cyclic_decomposition")
        self.assertEqual(group["primitive_basis_coordinates"], [])
        factor, = group["factors"]
        self.assertEqual(factor["order"], "9")
        self.assertEqual(factor["representative_digits"], 39)
        self.assertEqual(factor["representative"], [{"index": 0, "coefficient": "1"},
                                                   {"index": 1, "coefficient": "3"}])
        self.assertEqual(factor["boundary_preimage"], [{"index": 0, "coefficient": "1"}])
        self.assertEqual(group_at(result, 2, 12)["factors"][0]["order"], "3")
        self.assertEqual(result["summary"]["unresolved_bidegrees"], 0)

    def test_missing_or_precision_hidden_relation_not_plotted(self):
        basis = ((12,), (12, 12), (12,))
        maps = {0: ((9, 27),), 1: ((9,), (-3,))}
        unresolved = group_at(cohomology_data(inspection(basis, maps, digits=3)), 1, 12)
        self.assertEqual(unresolved["status"], "unresolved_rank_not_saturated")
        self.assertEqual(unresolved["factors"], [])
        for missing, kind in ((0, "incoming"), (1, "outgoing")):
            with self.subTest(missing=kind):
                kept = {s: rows for s, rows in maps.items() if s != missing}
                unresolved = group_at(cohomology_data(inspection(basis, kept)), 1, 12)
                self.assertEqual(unresolved["status"], f"unresolved_missing_{kind}")
                self.assertEqual(unresolved["factors"], [])

    def test_only_known_unit_free_and_include_all_finite_factors(self):
        data = inspection(((0, 12, 12), (12, 12), ()),
                          {0: ((0, 0), (3, 0), (0, 9)), 1: ((), ())})
        result = cohomology_data(data)
        unit = group_at(result, 0, 0)
        self.assertEqual(unit["status"], "certified_unit")
        self.assertIsNone(unit["factors"][0]["order"])
        quotient = group_at(result, 1, 12)
        self.assertEqual([factor["order"] for factor in quotient["factors"]], ["3", "9"])


if __name__ == "__main__":
    unittest.main()
