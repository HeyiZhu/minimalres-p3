#!/usr/bin/env python3
"""Regression tests for the local BP3 presentation and reduction witnesses."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from bp3_local_reduce import LocalReducer


def combine(columns, coefficients, size):
    return tuple(sum(int(c) * int(column[i]) for column, c in zip(columns, coefficients))
                 for i in range(size))


class LocalReductionTests(unittest.TestCase):
    def assert_witness(self, reducer, incoming, w, result):
        self.assertTrue(result["identity_verified"])
        cycles = [g["cochain"] for g in reducer.presentation()["generators"]]
        cycle_sum = combine(cycles, result["coordinates"], len(w))
        boundary = combine(incoming, result["preimage"], len(w))
        modulus = 3 ** result["known_digits"]
        self.assertEqual(tuple((x - y - z) % modulus for x, y, z in zip(w, cycle_sum, boundary)),
                         (0,) * len(w))

    def test_degree_twelve_with_bockstein_seeds(self):
        incoming, outgoing = ((9, 27),), ((9,), (-3,))
        reducer = LocalReducer(incoming, outgoing, 2, 1, 40, cutoff=2,
                               cycle_candidates=((1, -6),),
                               boundary_candidates=(((1,), (9, 27)),))
        presentation = reducer.presentation()
        self.assertEqual(presentation["known_digits"], 39)
        self.assertEqual(presentation["seed_counts"], {"cycle_basis": 1, "boundary_source_basis": 1})
        cycle, = presentation["generators"]
        self.assertEqual(cycle["cochain"], ["1", "3"])
        self.assertEqual(combine(outgoing, cycle["cochain"], 1), (0,))
        factor, = presentation["cyclic_factors"]
        self.assertEqual(factor["status"], "order_mod_precision")
        self.assertEqual(factor["annihilator_exponent"], 2)
        self.assertEqual(combine(incoming, factor["preimage"], 2), (9, 27))
        self.assertEqual(reducer.reduce((3, 9))["status"], "reduced_mod_precision")

        for multiple, coordinate, status in ((10, "1", "reduced_mod_precision"),
                                             (9, "0", "zero_mod_precision")):
            with self.subTest(multiple=multiple):
                w = (multiple, 3 * multiple)
                result = reducer.reduce(w)
                self.assertEqual(result["status"], status)
                self.assertEqual(result["coordinates"], [coordinate])
                self.assertEqual(result["preimage"], ["1"])
                self.assert_witness(reducer, incoming, w, result)

        pseudo = reducer.reduce((1, -6))
        self.assertEqual(pseudo["status"], "unresolved_truncated_noncycle")
        self.assertEqual(pseudo["cycle_check"]["residual"], ["27"])
        self.assertIsNone(pseudo["coordinates"])

    def test_mixed_relation_retains_boundary_preimage(self):
        incoming = ((3, 3),)
        reducer = LocalReducer(incoming, ((), ()), 2, 0, 8)
        presentation = reducer.presentation()
        relation, = presentation["relations"]
        self.assertEqual(relation["coefficients"], ["3", "3"])
        cycles = [g["cochain"] for g in presentation["generators"]]
        self.assertEqual(combine(cycles, relation["coefficients"], 2),
                         combine(incoming, relation["preimage"], 2))
        self.assertEqual([g["status"] for g in presentation["cyclic_factors"]],
                         ["order_mod_precision", "no_visible_relation"])
        for w in ((3, 0), (0, 3)):
            result = reducer.reduce(w)
            self.assertEqual(result["status"], "reduced_mod_precision")
            self.assert_witness(reducer, incoming, w, result)
        boundary = reducer.reduce((3, 3))
        self.assertEqual(boundary["status"], "zero_mod_precision")
        self.assert_witness(reducer, incoming, (3, 3), boundary)

    def test_high_pivot_discards_extra_modular_kernel_direction(self):
        reducer = LocalReducer((), ((3 ** 39,), (0,)), 2, 1, 40, cutoff=2)
        presentation = reducer.presentation()
        self.assertEqual(presentation["known_digits"], 1)
        self.assertEqual(presentation["outgoing_pivot_valuations"], [39])
        self.assertEqual([g["cochain"] for g in presentation["generators"]], [["0", "1"]])
        artifact = reducer.reduce((3, 0))
        self.assertEqual(artifact["cycle_check"]["known_digits"], 40)
        self.assertEqual(artifact["status"], "zero_mod_precision")
        self.assert_witness(reducer, (), (3, 0), artifact)
        self.assertEqual(reducer.reduce((1, 0))["status"], "unresolved_truncated_noncycle")

    def test_missing_maps_leave_reduction_unresolved(self):
        for incoming, outgoing, status in (((), None, "unresolved_missing_outgoing"),
                                           (None, ((0,),), "unresolved_missing_incoming")):
            with self.subTest(status=status):
                reducer = LocalReducer(incoming, outgoing, 1, 1, 40)
                result = reducer.reduce((0,))
                self.assertEqual(result["status"], status)
                self.assertFalse(result["identity_verified"])

    def test_reject_incompatible_adjacent_maps(self):
        with self.assertRaisesRegex(ValueError, r"d\^2 = 0"):
            LocalReducer(((9, 0),), ((9,), (-3,)), 2, 1, 40)


if __name__ == "__main__":
    unittest.main()
