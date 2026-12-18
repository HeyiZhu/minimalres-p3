#!/usr/bin/env python3
"""End-to-end checks of ordered Yoneda products against the saved primitive maps."""

import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import run_bp3_range as runner
from reduce_bp3 import local_reducer
from yoneda_products_bp3 import Generator, verify_swaps


def command(arguments):
    return subprocess.run(
        [str(arg) for arg in arguments], capture_output=True, text=True, timeout=180,
        env={**os.environ, "OMP_NUM_THREADS": "1", "UBSAN_OPTIONS": "halt_on_error=1"},
    )


class YonedaRangeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with_root = tempfile.TemporaryDirectory(prefix="bp3-yoneda-test-")
        cls.addClassCleanup(with_root.cleanup)
        cls.tmp = Path(with_root.name)
        args = runner.build_parser().parse_args([
            "--bin-dir", str(BIN), "--output-dir", str(cls.tmp / "sphere"),
            "--max-degree", "28", "--max-s", "5", "--bockstein-cutoff", "3",
        ])
        cls.run_dir = runner.run_range(args)
        reports = cls.run_dir / "reports"
        cls.data = json.loads((reports / "complex.json").read_text())
        chart = json.loads((reports / "anss-e2.json").read_text())
        cls.factors = {
            f["id"]: (g["s"], g["internal_t"], f)
            for g in chart["groups"] for f in g["factors"]
        }
        cls.input_hash = runner.sha256(reports / "anss-e2.json")
        cls.csv = cls.tmp / "products.csv"
        cls.base_cmd = [sys.executable, ROOT / "scripts/yoneda_products_bp3.py",
                        cls.run_dir, "--bin-dir", BIN]
        result = command([*cls.base_cmd, "--max-degree", 28, "--max-s", 5, "--output", cls.csv])
        if result.returncode:
            raise RuntimeError(result.stdout + result.stderr)
        cls.stdout = result.stdout
        with cls.csv.open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        cls.by_pair = {(r["left_id"], r["right_id"]): r for r in rows}
        if len(rows) != len(cls.by_pair):
            raise AssertionError("duplicate ordered pair in CSV")

    def test_every_ordered_pair_and_degree(self):
        expected = {(a, b) for a, (s, t, _) in self.factors.items()
                    for b, (k, u, _) in self.factors.items() if s + k <= 5 and t + u <= 28}
        self.assertEqual(set(self.by_pair), expected)
        self.assertEqual(len(expected), 65)
        for (a, b), row in self.by_pair.items():
            s, t, _ = self.factors[a]
            k, u, _ = self.factors[b]
            with self.subTest(left=a, right=b):
                self.assertIn(f"F_{a}({b})", self.stdout)
                self.assertEqual([int(row[field]) for field in
                                  ("left_s", "left_t", "left_stem", "right_s", "right_t",
                                   "right_stem", "target_s", "target_t", "target_stem")],
                                 [s, t, t-s, k, u, u-k, s+k, t+u, t+u-s-k])
                sign = (-1) ** (s * k)
                self.assertEqual(int(row["swap_sign"]), sign)
                self.assertEqual(row["swap_verified"], "true")
                coords = json.loads(row["class_coordinates"])
                reverse = json.loads(self.by_pair[b, a]["class_coordinates"])
                for key in coords.keys() | reverse.keys():
                    order = self.factors[key][2]["order"]
                    difference = int(coords.get(key, 0)) - sign * int(reverse.get(key, 0))
                    self.assertEqual(difference % int(order) if order else difference, 0)

    def test_raw_cochains_and_class_coordinates(self):
        cache = {}
        for pair, row in self.by_pair.items():
            with self.subTest(pair=pair):
                degree = int(row["target_s"]), int(row["target_t"])
                if degree not in cache:
                    cache[degree] = local_reducer(self.data, *degree)
                reducer, bases = cache[degree]
                raw = {key: int(v) for key, v in json.loads(row["product_cochain"]).items()}
                basis = [item["id"] for item in bases["current"]]
                self.assertTrue(set(raw) <= set(basis))
                cycle = [raw.get(key, 0) for key in basis]
                self.assertEqual(int(row["cycle_digits"]), 40)
                for target_row in zip(*reducer.outgoing):
                    self.assertEqual(sum(a*b for a, b in zip(cycle, target_row)) % (3**40), 0)
                coords = json.loads(row["class_coordinates"])
                self.assertEqual(row["status"], "nonzero" if coords else "zero")
                difference = dict(raw)
                for key, c in coords.items():
                    s, t, factor = self.factors[key]
                    self.assertEqual((s, t), degree)
                    self.assertNotEqual(int(c), 0)
                    for term in factor["representative"]:
                        name = f"p{s}_{term['index']}"
                        difference[name] = difference.get(name, 0) - int(c) * int(term["coefficient"])
                delta = [difference.get(key, 0) for key in basis]
                reduction = reducer.reduce(delta)
                self.assertEqual(reduction["status"], "zero_mod_precision")
                digits = int(row["quotient_digits"])
                self.assertEqual(digits, reduction["known_digits"])
                # Verify the difference is a boundary directly in the exported matrices.
                image = [0] * len(delta)
                for col, c in zip(reducer.incoming, reduction["preimage"]):
                    for i, v in enumerate(col):
                        image[i] += int(c) * v
                self.assertTrue(all((x-y) % (3**digits) == 0 for x,y in zip(delta, image)))

    def test_known_ring_relations(self):
        unit, alpha, alpha2, beta = "e0_0_0", "e1_4_0", "e1_8_0", "e2_12_0"
        for key in self.factors:
            for pair in ((unit, key), (key, unit)):
                with self.subTest(pair=pair):
                    self.assertEqual(json.loads(self.by_pair[pair]["class_coordinates"]), {key: "1"})
        for pair in ((alpha, beta), (beta, alpha)):
            self.assertEqual(json.loads(self.by_pair[pair]["class_coordinates"]), {"e3_16_0": "1"})
        self.assertEqual(json.loads(self.by_pair[alpha, beta]["product_cochain"]), {"p3_0": "1"})
        # The alpha1 lift sends alpha2 to -3q/2, a nonzero cochain representing zero.
        a = self.by_pair[alpha, alpha2]
        q = json.loads(a["product_cochain"])
        self.assertEqual(set(q), {"p2_0"})
        self.assertEqual((2*int(q["p2_0"])+3) % (3**40), 0)
        self.assertEqual(a["status"], "zero")
        reverse = self.by_pair[alpha2, alpha]
        self.assertEqual(json.loads(reverse["product_cochain"]), {"p2_0": "-3"})
        self.assertEqual(reverse["status"], "zero")
        self.assertEqual(self.by_pair[alpha, alpha]["status"], "zero")
        self.assertEqual(self.by_pair[beta, beta]["status"], "nonzero")
        # Both associations of alpha1*beta1^2 agree, allowing the chart's choice of unit.
        beta_square = int(json.loads(self.by_pair[beta, beta]["class_coordinates"])["e4_24_0"])
        left = int(json.loads(self.by_pair["e3_16_0", beta]["class_coordinates"])["e5_28_0"])
        right = int(json.loads(self.by_pair[alpha, "e4_24_0"]["class_coordinates"])["e5_28_0"])
        self.assertEqual((left - beta_square*right) % 3, 0)
        self.assertEqual(runner.sha256(self.run_dir / "reports/anss-e2.json"), self.input_hash)

    def test_nonzero_odd_swap_sign(self):
        # The small sphere fixture has no nonzero odd/odd products. Distinguish
        # the two possible signs on a nonzero cyclic coordinate independently.
        a = Generator("a", "", 1, 4, [])
        b = Generator("b", "", 3, 16, [])
        groups = {(4, 20): {"factors": [{"id": "g", "order": "9"}]}}
        precision = {(4, 20): 39}
        pairs = [(a, b), (b, a)]
        verify_swaps(groups, pairs, [{"g": 4}, {"g": 5}], precision)
        with self.assertRaises(ArithmeticError):
            verify_swaps(groups, pairs, [{"g": 4}, {"g": 4}], precision)

    def test_ordered_quotient_section_in_saved_resolution(self):
        run = runner.run_range(runner.build_parser().parse_args([
            "--bin-dir", str(BIN), "--output-dir", str(self.tmp / "sphere36"),
            "--max-degree", "36", "--max-s", "4", "--bockstein-cutoff", "3",
        ]))
        result = command([BIN / "bp3_product_helpers_test", run / "raw", 36, 5])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("PASS ordered quotient section", result.stdout)

    def test_output_limits_and_no_clobber(self):
        initial = self.csv.read_bytes()
        duplicate = command([*self.base_cmd, "--max-degree", 28, "--max-s", 5, "--output", self.csv])
        self.assertNotEqual(duplicate.returncode, 0)
        self.assertEqual(self.csv.read_bytes(), initial)
        path = self.tmp / "invalid.csv"
        for args in (["--max-s", 6], ["--max-degree", 29]):
            result = command([*self.base_cmd, *args, "--output", path])
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(path.exists())
        smaller = self.tmp / "small.csv"
        result = command([*self.base_cmd, "--max-degree", 16, "--max-s", 3,
                          "--max-stem", 10, "--output", smaller])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        expected = {pair for pair, row in self.by_pair.items() if int(row["target_t"]) <= 16
                    and int(row["target_s"]) <= 3 and int(row["target_stem"]) <= 10}
        with smaller.open(encoding="utf-8", newline="") as stream:
            self.assertEqual({(r["left_id"], r["right_id"]) for r in csv.DictReader(stream)}, expected)

    def test_explicit_multiplier_and_batch_errors(self):
        request = self.tmp / "request.txt"
        output = self.tmp / "native.jsonl"
        raw = [BIN / "bp3_lift", self.run_dir / "raw", 28, 6, "batch",
               "--known-digits", 40, "--batch-input", request, "--evaluate-output", output]
        # Check linearity in the lifted class, including a non-generator and zero.
        request.write_text("lift 2 12 0=2\napply 1 4 0=1\nlift 2 12\napply 1 4 0=1\n")
        result = command(raw)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        doubled, zero = [json.loads(line) for line in output.read_text().splitlines()]
        for result in (doubled, zero):
            for check in ("augmentation", "signed_chain", "source_cycle", "primitive_reconstruction", "target_cycle"):
                self.assertIs(result["verification"][check], True)
        self.assertEqual(zero["output"], [])
        doubled_raw = {f"p3_{term['index']}": int(term["coefficient"]) for term in doubled["output"]}
        original = json.loads(self.by_pair["e2_12_0", "e1_4_0"]["product_cochain"])
        self.assertTrue(doubled_raw)
        for key in doubled_raw.keys() | original.keys():
            self.assertEqual((doubled_raw.get(key, 0) - 2*int(original.get(key, 0))) % (3**40), 0)
        # An invalid multiplier after a valid block must not publish a partial table.
        failure = self.tmp / "bad.jsonl"
        for invalid in ("lift 1 12 2=1\napply 0 0 0=1\n",  # d(v1²a) = 9q
                        "lift 1 4 2=1\napply 0 0 0=1\n",   # index outside t=4
                        "lift 3 16 0=1\napply 3 16 0=1\n"):  # target outside saved range
            request.write_text("lift 0 0 0=1\napply 0 0 0=1\n" + invalid)
            result = command([*raw[:-1], failure])
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(failure.exists())
        # The same v1²a genuinely is a cycle modulo 9. Native diagnostics
        # must record the precision when evaluating it, including as multiplier.
        low = self.tmp / "two-digits.jsonl"
        request.write_text("lift 1 12 2=1\napply 0 0 0=1\n")
        arguments = list(raw[:-1])
        arguments[arguments.index("--known-digits") + 1] = 2
        result = command([*arguments, low])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        product = json.loads(low.read_text())
        self.assertEqual(product["verification"]["known_digits"], 2)
        self.assertEqual([(term["index"], term["coefficient"]) for term in product["output"]], [(2, "1")])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin-dir", required=True, type=Path)
    options, remaining = parser.parse_known_args()
    BIN = options.bin_dir.resolve()
    unittest.main(argv=[sys.argv[0], *remaining])
