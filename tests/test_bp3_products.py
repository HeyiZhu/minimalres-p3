#!/usr/bin/env python3
"""Check the raw alpha1 action and its optional reduction on fresh and saved runs."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import product_bp3 as product
import run_bp3_range as runner
from reduce_bp3 import load_inspection, local_reducer
from test_bp3_native_reducer import check_witnesses

BIN = None
PARENT = None
SAVED_RUNS = []


def maps_from(data):
    return {block["source_s"]: {row["source_index"]: row["terms"] for row in block["rows"]}
            for block in data["differentials"]}


def request(run, s, t, *terms, digits=None, reduce=False, bin_dir=None, raw_bounds=None):
    argv = [str(run), "--bin-dir", str(bin_dir or BIN), "--s", str(s), "--t", str(t)]
    for term in terms:
        argv += ["--term", term]
    if not terms:
        argv.append("--zero")
    if digits is not None:
        argv += ["--known-digits", str(digits)]
    if reduce:
        argv.append("--reduce")
    if raw_bounds:
        degree, length = raw_bounds
        argv += ["--max-degree", str(degree), "--resolution-length", str(length)]
    return product.build_parser().parse_args(argv)


def check_reduction(test, data, record, bidegree, cochain):
    """Recompute using Python, and verify witnesses against original exported d."""
    s, t = bidegree["s"], bidegree["t"]
    reducer, bases = local_reducer(data, s, t, record["reduction"]["input_digits"])
    terms = {term["index"]: int(term["coefficient"]) for term in cochain}
    vector = tuple(terms.get(item["index"], 0) for item in bases["current"])
    test.assertEqual(record["bases"], bases)
    test.assertEqual(record["presentation"], reducer.presentation())
    test.assertEqual(record["reduction"], reducer.reduce(vector))
    native = {"s": s, "t": t, "bases": {
        key: [item["index"] for item in basis] for key, basis in bases.items()},
        "presentation": record["presentation"], "reductions": [record["reduction"]]}
    check_witnesses(native, [vector], maps_from(data), f"alpha1 product ({s},{t})")


def check_lift(test, result, s, t):
    test.assertEqual(result["operation"], "alpha1_action")
    test.assertEqual(result["order_convention"], "F_alpha1(beta)")
    test.assertEqual(result["input_bidegree"], {"s": s, "t": t, "stem": t - s})
    test.assertEqual(result["target_bidegree"], {"s": s + 1, "t": t + 4, "stem": t + 3 - s})
    test.assertTrue(all(result["lift_verification"][key] is True for key in (
        "augmentation", "signed_chain", "source_cycle", "primitive_reconstruction", "target_cycle")))
    test.assertEqual([square["k"] for square in result["squares"]], list(range(s + 1)))


def check_product(test, run, s, t, *terms, digits=None):
    data, _ = load_inspection(run)
    result = product.compute_product(request(run, s, t, *terms, digits=digits, reduce=True))
    check_lift(test, result, s, t)
    for side, degree, cochain in (("input", "input_bidegree", "input_cochain"),
                                 ("target", "target_bidegree", "product_cochain")):
        check_reduction(test, data, result[side], result[degree], result[cochain])
    return result


def check_cocycle(test, result, s, t):
    check_lift(test, result, s, t)
    test.assertEqual(result["schema_version"], 2)
    test.assertEqual(result["result_kind"], "primitive_cocycle")
    test.assertNotIn("input", result)
    test.assertNotIn("target", result)


def check_examples(test, run):
    data, _ = load_inspection(run)
    digits = data["bounds"]["known_digits"]
    before = {str(p.relative_to(run)): runner.sha256(p)
              for folder in (run / "raw", run / "reports") for p in folder.iterdir() if p.is_file()}
    manifest_before = (run / "manifest.json").read_bytes()
    a = check_product(test, run, 1, 8, "p1_1=1")
    test.assertEqual(len(a["product_cochain"]), 1)
    term, = a["product_cochain"]
    test.assertEqual(term["id"], "p2_0")
    test.assertEqual((2 * int(term["coefficient"]) + 3) % 3 ** digits, 0)
    test.assertEqual(a["target"]["reduction"]["status"], "zero_mod_precision")
    test.assertTrue(a["target"]["reduction"]["identity_verified"])
    test.assertTrue(any(int(c) for c in a["target"]["reduction"]["preimage"]))
    if data["bounds"]["resolution_length"] >= 4:
        b = check_product(test, run, 2, 12, "p2_0=1")
        test.assertEqual([(term["id"], term["coefficient"]) for term in b["product_cochain"]], [("p3_0", "1")])
        test.assertEqual(b["target"]["reduction"]["status"], "reduced_mod_precision")
        test.assertEqual(b["target"]["reduction"]["normal_coordinates"], ["1"])
        factor, = b["target"]["presentation"]["cyclic_factors"]
        test.assertEqual(factor["annihilator_exponent"], 1)
        test.assertEqual(factor["cochain"], ["1"])
        test.assertEqual(b["target"]["reduction"]["known_digits"], digits)
    test.assertEqual(manifest_before, (run / "manifest.json").read_bytes())
    test.assertEqual(before, {str(p.relative_to(run)): runner.sha256(p)
                             for folder in (run / "raw", run / "reports")
                             for p in folder.iterdir() if p.is_file()})


class ProductTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        PARENT.mkdir(parents=True, exist_ok=True)
        cls.evidence = Path(tempfile.mkdtemp(prefix="bp3-products-", dir=PARENT))
        args = runner.build_parser().parse_args([
            "--bin-dir", str(BIN), "--output-dir", str(cls.evidence / "t16-l4"),
            "--max-degree", "16", "--max-s", "3", "--bockstein-cutoff", "2"])
        cls.bundle = runner.run_range(args)

    def test_worked_examples(self):
        check_examples(self, self.bundle)

    def test_raw_resolution_and_lift_are_sufficient(self):
        # Produce a resolution with the original three commands, before any inspection.
        generated = self.evidence / "uninspected"
        generated.mkdir()
        for name, arguments in (("mr_st", ["16", "5"]), ("BPtab", ["16"]), ("mr_BP", ["16", "4"])):
            completed = subprocess.run([str(BIN / name), *arguments], cwd=generated,
                                       env={**os.environ, "OMP_NUM_THREADS": "1"},
                                       capture_output=True, text=True, timeout=120)
            self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        raw = self.evidence / "lift-inputs"
        raw.mkdir()
        for suffix in ("etaL", "R2L", "delta", "BPgens", "BPres", *(f"BPmaps{s}" for s in range(5))):
            name = "16_" + suffix
            (raw / name).symlink_to(generated / name)
        only_lift = self.evidence / "lift-executable"
        only_lift.mkdir()
        (only_lift / "bp3_lift").symlink_to(BIN / "bp3_lift")
        options = {"bin_dir": only_lift, "raw_bounds": (16, 4)}
        a = product.compute_product(request(raw, 1, 8, "p1_1=1", digits=8, **options))
        check_cocycle(self, a, 1, 8)
        term, = a["product_cochain"]
        self.assertEqual(term["id"], "p2_0")
        self.assertNotEqual(int(term["coefficient"]), 0)
        self.assertEqual((2 * int(term["coefficient"]) + 3) % 3**8, 0)
        b = product.compute_product(request(raw, 2, 12, "p2_0=1", **options))
        check_cocycle(self, b, 2, 12)
        self.assertEqual([(item["id"], item["coefficient"]) for item in b["product_cochain"]],
                         [("p3_0", "1")])

    def test_manifest_without_reports(self):
        run = self.evidence / "no-reports"
        run.mkdir()
        (run / "raw").symlink_to(self.bundle / "raw", target_is_directory=True)
        manifest = json.loads((self.bundle / "manifest.json").read_text())
        for field in ("inspection_bounds", "verification", "displayed_basis_status_counts", "additive_e2"):
            manifest.pop(field, None)
        path = run / "manifest.json"
        path.write_text(json.dumps(manifest))
        bin_dir = run / "bin"
        bin_dir.mkdir()
        (bin_dir / "bp3_lift").symlink_to(BIN / "bp3_lift")
        product_result = product.compute_product(request(run, 0, 0, "p0_0=1", bin_dir=bin_dir))
        check_cocycle(self, product_result, 0, 0)
        self.assertEqual([(x["id"], x["coefficient"]) for x in product_result["product_cochain"]],
                         [("p1_0", "1")])
        self.assertFalse((run / "reports").exists())
        self.assertTrue(product_result["source"]["hashes_checked_against_manifest"])
        manifest["data_sha256"]["raw/16_BPres"] = "0" * 64
        path.write_text(json.dumps(manifest))
        with self.assertRaises(ValueError):
            product.compute_product(request(run, 0, 0, "p0_0=1", bin_dir=bin_dir))
        # The range runner writes hashes only after rendering. A failed report
        # may still leave the original, completed native calculation usable.
        manifest.pop("data_sha256")
        manifest["status"] = "failed"
        path.write_text(json.dumps(manifest))
        recovered = product.compute_product(request(run, 0, 0, "p0_0=1", bin_dir=bin_dir))
        self.assertFalse(recovered["source"]["hashes_checked_against_manifest"])
        self.assertEqual(recovered["product_cochain"], product_result["product_cochain"])
        manifest["commands"] = []
        path.write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, "completed BP resolution"):
            product.compute_product(request(run, 0, 0, "p0_0=1", bin_dir=bin_dir))

    def test_unit_alpha1_square_and_zero_input(self):
        unit = check_product(self, self.bundle, 0, 0, "p0_0=1")
        self.assertEqual([(t["id"], t["coefficient"]) for t in unit["product_cochain"]], [("p1_0", "1")])
        square = check_product(self, self.bundle, 1, 4, "p1_0=1")
        self.assertEqual(square["product_cochain"], [])
        self.assertEqual(square["target"]["reduction"]["status"], "zero_mod_precision")
        zero = check_product(self, self.bundle, 2, 12)
        self.assertEqual(zero["product_cochain"], [])
        self.assertEqual(zero["target"]["reduction"]["status"], "zero_mod_precision")

    def test_boundaries_and_representative_independence(self):
        original = check_product(self, self.bundle, 2, 12, "p2_0=1")
        changed = check_product(self, self.bundle, 2, 12, "p2_0=4")
        killed = check_product(self, self.bundle, 2, 12, "p2_0=3")
        self.assertEqual(changed["target"]["reduction"]["normal_coordinates"],
                         original["target"]["reduction"]["normal_coordinates"])
        self.assertEqual(killed["target"]["reduction"]["status"], "zero_mod_precision")
        self.assertTrue(any(int(c) for c in killed["target"]["reduction"]["preimage"]))

    def test_precision_and_multiterm_cycle(self):
        a = check_product(self, self.bundle, 1, 8, "p1_1=1", digits=8)
        term, = a["product_cochain"]
        self.assertEqual((2 * int(term["coefficient"]) + 3) % 3 ** 8, 0)
        self.assertEqual(a["target"]["reduction"]["known_digits"], 8)
        z = check_product(self, self.bundle, 1, 12, "p1_2=1", "p1_4=3")
        self.assertEqual(z["product_cochain"], [])
        self.assertEqual(z["known_digits"], 40)
        self.assertEqual(z["input"]["reduction"]["known_digits"], 39)
        self.assertEqual(z["target"]["reduction"]["known_digits"], 39)
        huge = 3 ** 90 + 1
        repeated = check_product(self, self.bundle, 2, 12, f"p2_0={huge}", f"p2_0={-huge}", "p2_0=1")
        self.assertEqual([(x["id"], x["coefficient"]) for x in repeated["product_cochain"]], [("p3_0", "1")])

    def test_invalid_inputs(self):
        cases = [(1, 12, ("p1_2=1",), None),
                 (1, 12, ("p1_2=1", "p1_4=-6"), None),
                 (1, 8, ("p1_0=1", "p1_0=-1"), None),
                 (1, 8, ("p2_0=1",), None),
                 (1, 8, ("p1_999=1",), None),
                 (1, 16, ("p1_3=1",), None),
                 (3, 16, ("p3_0=1",), None),
                 (2, 12, ("p2_0=1",), 0),
                 (2, 12, ("p2_0=1",), 41)]
        for s, t, terms, digits in cases:
            with self.subTest(s=s, t=t, terms=terms, digits=digits):
                with self.assertRaises((ValueError, RuntimeError)):
                    product.compute_product(request(self.bundle, s, t, *terms, digits=digits))
        with self.assertRaisesRegex(RuntimeError, r"p1_0 .*t=4.*requested \(s,t\)=\(1,8\)"):
            product.compute_product(request(self.bundle, 1, 8, "p1_0=1"))

    def test_native_primitive_reconstruction(self):
        result = subprocess.run([str(BIN / "bp3_product_helpers_test"), str(self.bundle / "raw"), "16", "4"],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout)

    def test_command_and_exclusive_output(self):
        output = self.evidence / "example-b.json"
        command = [sys.executable, str(ROOT / "scripts/product_bp3.py"), str(self.bundle),
                   "--bin-dir", str(BIN), "--s", "2", "--t", "12", "--term", "p2_0=1"]
        completed = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        self.assertEqual(completed.returncode, 0, completed.stdout)
        self.assertIn("p3_0", completed.stdout)
        self.assertIn("40", completed.stdout)
        completed = subprocess.run(command + ["--output", str(output)], text=True,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        self.assertEqual(completed.returncode, 0, completed.stdout)
        evidence = json.loads(output.read_text())
        check_cocycle(self, evidence, 2, 12)
        self.assertEqual([(x["id"], x["coefficient"]) for x in evidence["product_cochain"]],
                         [("p3_0", "1")])
        diagnostics = subprocess.run(command + ["--reduce", "--json"], text=True,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        self.assertEqual(diagnostics.returncode, 0, diagnostics.stdout)
        reduced = json.loads(diagnostics.stdout)
        self.assertEqual(reduced["target"]["reduction"]["normal_coordinates"], ["1"])
        self.assertEqual([(i["index"], i["coefficient"]) for i in evidence["product_cochain"]],
                         [(i["index"], i["coefficient"]) for i in reduced["product_cochain"]])
        before = output.read_bytes()
        repeated = subprocess.run(command + ["--output", str(output)], text=True,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        self.assertNotEqual(repeated.returncode, 0, repeated.stdout)
        self.assertEqual(before, output.read_bytes())

    def test_fraction_display_at_lift_precision(self):
        for digits in (8, 40):
            modulus = 3 ** digits
            half_residue = (modulus - 1) // 2
            terms = [{"id": "p3_5", "coefficient": "-1"}, {"id": "p3_435", "coefficient": "-2"},
                     {"id": "p3_815", "coefficient": str(half_residue)}]
            self.assertEqual(product.format_cochain(terms, digits), "-p3_5 - 2*p3_435 - (1/2)*p3_815")
            self.assertEqual(str(product.display_coefficient(-half_residue, modulus)), "1/2")
            self.assertEqual(terms[-1]["coefficient"], str(half_residue))
        self.assertEqual(str(product.display_coefficient(123456, 3**40)), "123456")
        self.assertEqual(str(product.display_coefficient(1, 3)), "1")

    def test_saved_runs(self):
        for run in SAVED_RUNS:
            with self.subTest(run=run):
                check_examples(self, run)


def main():
    global BIN, PARENT, SAVED_RUNS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin-dir", type=Path, required=True)
    parser.add_argument("--output-parent", type=Path, default=ROOT / "build-p3/product-test-runs")
    parser.add_argument("--run", type=Path, action="append", default=[], help="also check worked examples on a saved run")
    args, remaining = parser.parse_known_args()
    BIN, PARENT = args.bin_dir.resolve(), args.output_parent.resolve()
    SAVED_RUNS = [run.resolve() for run in args.run]
    unittest.main(argv=[sys.argv[0], *remaining])


if __name__ == "__main__":
    main()
