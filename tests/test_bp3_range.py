#!/usr/bin/env python3
"""Unit tests, plus native end-to-end checks when --bin-dir is provided."""

import argparse
import base64
import contextlib
import gzip
import io
import json
from pathlib import Path
import re
import subprocess
import struct
import sys
import tempfile
import unittest
from unittest import mock
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
import run_bp3_range as runner
import bp3_report as report
import bp3_run_reports as run_reports
import view_bp3_run as viewer
from test_bp3_native_reducer import check_run as check_native_reducer

NATIVE = None
OUTPUT_PARENT = None


def fixture():
    def check(status,residual=None,cutoff=2):
        return {"status":status,"known_digits":40,"cutoff":cutoff,"residual":residual or [],"residual_min_valuation":None}
    return {"schema_version":1,"prime":3,"storage_digits":40,
            "bounds":{"max_internal_degree":12,"resolution_length":2,"report_s_max":1,"known_digits":40,
                      "bockstein_cutoff_mode":"constant","bockstein_cutoffs":[2,2]},
            "verification":{"chain_check":{"status":"verified_modulo","rows_checked":2,"compositions_checked":1,"known_digits":40},"saved_maps_match_reconstruction":True},
            "cochains":[{"s":0,"differential_available":True,"basis":[{"index":0,"internal_t":12,"stem":12,"label":"v1^3[0]&<x>","gen_pos":0,"monomial_exponents":[3,0,0,0,0],"cycle_check":check("noncycle",[{"index":0,"coefficient":"9"}])}]},
                        {"s":1,"differential_available":True,"basis":[{"index":0,"internal_t":12,"stem":11,"label":"[0]","gen_pos":0,"monomial_exponents":[0]*5,"cycle_check":check("cycle_mod_precision")}]},
                        {"s":2,"differential_available":False,"basis":[{"index":0,"internal_t":12,"stem":10,"label":"[0]","gen_pos":0,"monomial_exponents":[0]*5,"cycle_check":check("unknown_missing_differential",cutoff=None)}]}],
            "differentials":[{"source_s":0,"target_s":1,"rows":[{"source_index":0,"terms":[{"index":0,"coefficient":"9"}]}]},
                             {"source_s":1,"target_s":2,"rows":[{"source_index":0,"terms":[]}]}],
            "bockstein_tables":[{"s":1,"entries":[{"entry_index":0,"kind":"untagged","internal_t":12,"cycle_name":{"filtration":0,"gen_pos":0},"tag_name":None,"full_tag":[],"full_cycle":[{"index":0,"coefficient":"1"}],"cycle_check":check("truncated_noncycle",[{"index":0,"coefficient":"27"}])}]}]}


class ReportTests(unittest.TestCase):
    def config(self,*extra):
        return runner.resolve_config(runner.build_parser().parse_args(["--bin-dir","unused","--output-dir","unused",*extra]))

    def test_bounds_are_independent(self):
        config = self.config("--max-s","2","--resolution-length","8","--bockstein-cutoff","2")
        self.assertEqual(config["bockstein_cutoffs"],[2]*8)
        self.assertEqual(config["model_length"],9)
        self.assertEqual(self.config()["resolution_length"],3)

    def test_invalid_bounds(self):
        cases = [("--max-degree","512"),("--max-degree","-1"),("--max-s","40"),
                 ("--resolution-length","40"),("--known-digits","0"),
                 ("--known-digits","3","--bockstein-cutoff","3"),
                 ("--known-digits","2"),("--max-s","3","--resolution-length","2"),
                 ("--timeout","0")]
        for case in cases:
            with self.subTest(case=case),self.assertRaises(ValueError):
                self.config(*case)

    def test_reports_and_escaping(self):
        data = fixture()
        with tempfile.TemporaryDirectory() as directory:
            report.generate_reports(data,directory)
            directory = Path(directory)
            text = (directory/"complex.txt").read_text()
            self.assertIn("not an Ext basis",text)
            self.assertIn("residual=27*p2_0",text)
            self.assertIn("unknown: outgoing differential missing",text)
            self.assertIn("d(p0_0) = 9*p1_0",text)
            tex = (directory/"complex.tex").read_text()
            self.assertIn(r"v\_1\textasciicircum{}3[0-0]",tex)
            html = (directory/"chart.html").read_text()
            self.assertIn("<title>Primitive cochain complex for the 3-local sphere</title>",html)
            self.assertIn("v_1^3[0-0]</text>",html)
            self.assertNotIn("v1^3[0]&<x>",html)
            ET.fromstring((directory/"primitive-complex.svg").read_text())

    def test_coefficient_strings_preserved(self):
        value = str(3**40-1)
        self.assertEqual(report.format_vector([{"index":0,"coefficient":value}],2),value+"*p2_0")
        self.assertEqual(report.format_vector([{"index":0,"coefficient":"-1"},{"index":1,"coefficient":"3"}],1),"-p1_0 + 3*p1_1")

    def test_sidebar_data_is_safe_and_exact(self):
        data = fixture()
        hostile = '</script><script>throw "must remain data"</script>'
        data["cochains"][0]["basis"][0]["label"] = hostile
        data["differentials"][0]["rows"][0]["terms"][0]["coefficient"] = str(3**40-1)
        with tempfile.TemporaryDirectory() as directory:
            report.generate_chart(data, directory)
            html = (Path(directory)/"chart.html").read_text()
            self.assertNotIn(hostile, html)
            embedded = re.findall(r'<script[^>]*type="application/json"[^>]*>(.*?)</script>', html, re.S)
            self.assertEqual(len(embedded), 1)
            decoded = json.loads(embedded[0])
            self.assertEqual(decoded["cochains"][0]["basis"][0]["label"], hostile)
            self.assertEqual(decoded["differentials"][0]["rows"][0]["terms"][0]["coefficient"], str(3**40-1))
            self.assertIn('id="dot-details"', html)
            self.assertIn('data-basis-id="p1_0"', html)

    def test_refresh_preserves_computation_and_tracks_rendering(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            reports = root/"reports"; reports.mkdir()
            raw = root/"raw"; raw.mkdir()
            (raw/"native").write_bytes(b"original native data")
            (reports/"complex.json").write_text(json.dumps(fixture()))
            (reports/"complex.txt").write_text("preserve this mathematical report")
            (reports/"chart.html").write_text("old chart")
            (reports/"primitive-complex.svg").write_text("old SVG")
            protected = {"raw/native":runner.sha256(raw/"native"),
                         "reports/complex.json":runner.sha256(reports/"complex.json"),
                         "reports/complex.txt":runner.sha256(reports/"complex.txt")}
            manifest = {"status":"passed_bounded_modular_checks", "source_sha256":{"original":"source"},
                        "data_sha256":{**protected, "reports/chart.html":runner.sha256(reports/"chart.html"),
                                       "reports/primitive-complex.svg":runner.sha256(reports/"primitive-complex.svg")}}
            (root/"manifest.json").write_text(json.dumps(manifest))
            chart, changed = viewer.refresh_chart(root)
            self.assertTrue(changed)
            self.assertEqual(chart, (reports/"chart.html").resolve())
            current = json.loads((root/"manifest.json").read_text())
            self.assertEqual(current["source_sha256"],manifest["source_sha256"])
            self.assertEqual(current["status"],manifest["status"])
            self.assertEqual(len(current["chart_refreshes"]),1)
            self.assertEqual({p:runner.sha256(root/p) for p in protected},protected)
            self.assertEqual(current["data_sha256"]["reports/chart.html"],runner.sha256(chart))
            e2 = json.loads((reports/"anss-e2.json").read_text())
            self.assertEqual(e2["source"]["sha256"],protected["reports/complex.json"])
            factor = next(group["factors"][0] for group in e2["groups"] if group["s"] == 1)
            self.assertEqual(factor["order"],"9")
            e2_html = (reports/"anss-e2.html").read_text()
            self.assertIn(f'data-basis-id="{factor["id"]}"',e2_html)
            e2_svg = ET.parse(reports/"anss-e2.svg")
            self.assertFalse(any("marker-end" in node.attrib for node in e2_svg.iter()))
            self.assertFalse(viewer.refresh_chart(root)[1])
            (reports/"complex.json").write_text("altered mathematical data")
            original_chart = chart.read_bytes()
            with self.assertRaisesRegex(ValueError,"computation data changed"):
                viewer.refresh_chart(root)
            self.assertEqual(chart.read_bytes(),original_chart)

    def test_chrome_selection_avoids_html_file_association(self):
        with tempfile.TemporaryDirectory() as directory:
            chart = Path(directory)/"chart with spaces.html"
            chart.write_text("chart")
            result = subprocess.CompletedProcess([],0,"","")
            with mock.patch.object(viewer.sys,"platform","darwin"), \
                 mock.patch.object(viewer.subprocess,"run",return_value=result) as launch, \
                 mock.patch.object(viewer.webbrowser,"open") as default_browser:
                viewer.open_chart(chart,"chrome")
                self.assertEqual(launch.call_args.args[0],["open","-a","Google Chrome",chart.resolve().as_uri()])
                default_browser.assert_not_called()
            with mock.patch.object(viewer.subprocess,"run") as launch:
                viewer.open_chart(chart,"none")
                launch.assert_not_called()

    def test_refuse_existing_data(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            for name in runner.TOOLS:
                path = directory/name
                path.write_text("#!/bin/sh\nexit 0\n")
                path.chmod(0o755)
            output = directory/"output"; output.mkdir(); (output/"keep").write_text("retained")
            args = runner.build_parser().parse_args(["--bin-dir",str(directory),"--output-dir",str(output)])
            with self.assertRaisesRegex(ValueError,"new or empty"):
                runner.run_range(args)
            self.assertEqual((output/"keep").read_text(),"retained")

    def test_failed_run_retains_manifest_and_log(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            for name in runner.TOOLS:
                path = directory/name
                path.write_text("#!/bin/sh\nprintf 'expected test failure\\n'\nexit 3\n")
                path.chmod(0o755)
            output = directory/"failed-run"
            args = runner.build_parser().parse_args(["--bin-dir",str(directory),"--output-dir",str(output)])
            with contextlib.redirect_stdout(io.StringIO()),self.assertRaisesRegex(RuntimeError,"mr_st failed"):
                runner.run_range(args)
            manifest = json.loads((output/"manifest.json").read_text())
            self.assertEqual(manifest["status"],"failed")
            self.assertEqual(manifest["commands"][0]["returncode"],3)
            self.assertIn("expected test failure",(output/"logs/mr_st.log").read_text())


@unittest.skipUnless(NATIVE,"native --bin-dir not supplied")
class NativeTests(unittest.TestCase):
    def test_fresh_range_and_inspection_variants(self):
        OUTPUT_PARENT.mkdir(parents=True,exist_ok=True)
        root = Path(tempfile.mkdtemp(prefix="bp3-step1-",dir=OUTPUT_PARENT))
        print(f"Step 1 test evidence: {root}",flush=True)
        args = runner.build_parser().parse_args(["--bin-dir",str(NATIVE),"--output-dir",str(root/"t16"),"--max-degree","16","--max-s","2","--bockstein-cutoff","2"])
        bundle = runner.run_range(args)
        exported = json.loads((bundle/"reports/anss-e2.json").read_text())
        self.assertEqual(exported["summary"]["plotted_summands"], 6)
        self.assertEqual(exported["summary"]["unresolved_bidegrees"], 0)
        source = bundle/"reports/complex.json"
        paged = root/"paged"
        with mock.patch.object(run_reports,"PAGE_THRESHOLD",0):
            run_reports.render_reports(source,paged,runner.sha256(source),include_text=True)
        self.assertEqual((paged/"complex.txt").read_bytes(), (bundle/"reports/complex.txt").read_bytes())
        self.assertEqual((paged/"complex.tex").read_bytes(), (bundle/"reports/complex.tex").read_bytes())
        regenerated = json.loads((paged/"anss-e2.json").read_text())
        def orders(data):
            return [(g["s"],g["internal_t"],g["status"],[f["order"] for f in g["factors"]])
                    for g in data["groups"]]
        self.assertEqual(orders(regenerated), orders(exported))
        self.assertIn('href="chart-t12.html', (paged/"chart.html").read_text())
        degree_page = (paged/"chart-t12.html").read_text()
        self.assertIn('data-basis-id="p1_2"', degree_page)
        payload = re.search(r'<script type="application/json" id="chart-data">(.*?)</script>',
                            degree_page, re.DOTALL)
        chart_data = json.loads(payload.group(1))
        packed = chart_data["packed_bockstein"]
        self.assertTrue(packed)
        original = json.loads(source.read_text())
        for table in original["bockstein_tables"]:
            expected = [entry for entry in table["entries"] if entry["internal_t"] == 12]
            encoded = packed.get(str(table["s"]))
            actual = json.loads(gzip.decompress(base64.b64decode(encoded))) if encoded else []
            self.assertEqual(actual, expected)
        self.assertIn("new DecompressionStream('gzip')", degree_page)
        check_native_reducer(bundle, NATIVE/"bp3_inspect", require_degree_twelve=True)
        lift = [str(NATIVE/"bp3_lift"), str(bundle/"raw"), "16", "3"]
        for name, identity in (("unit", "Fd"), ("alpha1", "-Fd")):
            result = subprocess.run(lift+[name, "--through-s", "1", "--max-source-degree", "12", "--trace"],
                                    text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
            (root/(name+"-lift.log")).write_text(result.stdout)
            self.assertEqual(result.returncode,0,result.stdout)
            self.assertIn(f"PASS {name}: augmentation and dF = {identity} modulo 3^40", result.stdout)
            if name == "alpha1":
                # A nonzero square distinguishes the signed and unsigned maps.
                self.assertIn("dF=[2-0] | Fd=(-1)*[2-0]", result.stdout)
        for flags, message in ((["--max-source-degree", "13"], "lift shift exceeds"),
                               (["--through-s", "2"], "one more source and target term")):
            result = subprocess.run(lift+["alpha1", *flags], text=True, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, timeout=120)
            self.assertNotEqual(result.returncode,0,result.stdout)
            self.assertIn(message,result.stdout)
        initial = json.loads((bundle/"reports/complex.json").read_text())
        self.assertEqual(initial["bounds"]["resolution_length"],3)
        self.assertEqual(initial["bounds"]["bockstein_cutoffs"],[2,2,2])
        entries = [e for table in initial["bockstein_tables"] if table["s"]==1 for e in table["entries"] if e.get("internal_t")==12 and e["kind"]=="untagged"]
        self.assertTrue(any(e["cycle_check"]["status"]=="truncated_noncycle" and any(int(t["coefficient"])==27 for t in e["cycle_check"]["residual"]) for e in entries))
        native_files_before = {p.name:runner.sha256(p) for p in (bundle/"raw").iterdir() if p.is_file()}

        def inspect(label,known=40,cutoff=2,length=3,report_s=2):
            path = root/(label+".json")
            cmd = [str(NATIVE/"bp3_inspect"),"16",str(length),"--output",str(path),"--known-digits",str(known),"--report-s-max",str(report_s),"--bockstein-cutoff",str(cutoff)]
            result = subprocess.run(cmd,cwd=bundle/"raw",text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120)
            (root/(label+".log")).write_text(result.stdout)
            self.assertEqual(result.returncode,0,result.stdout[-4000:])
            return json.loads(path.read_text())

        cutoff3 = inspect("cutoff3",cutoff=3)
        self.assertEqual(initial["differentials"],cutoff3["differentials"])
        self.assertEqual(cutoff3["bounds"]["bockstein_cutoffs"],[3,3,3])
        entries3 = [e for table in cutoff3["bockstein_tables"] if table["s"]==1 for e in table["entries"] if e.get("internal_t")==12 and e["kind"]=="untagged"]
        self.assertTrue(any(any(int(t["coefficient"])==81 for t in e["cycle_check"]["residual"]) for e in entries3))
        low = inspect("precision3",known=3)
        self.assertEqual(low["bounds"]["known_digits"],3)
        self.assertEqual(low["verification"]["chain_check"]["known_digits"],3)
        low_entries = [e for table in low["bockstein_tables"] if table["s"]==1 for e in table["entries"] if e.get("internal_t")==12 and e["kind"]=="untagged"]
        self.assertTrue(any(e["cycle_check"]["status"]=="cycle_mod_precision" for e in low_entries))
        top = inspect("top-missing",report_s=3)
        top_basis = next(c["basis"] for c in top["cochains"] if c["s"]==3)
        self.assertTrue(top_basis)
        self.assertTrue(all(b["cycle_check"]["status"]=="unknown_missing_differential" for b in top_basis))
        # Checked loading must reject incomplete/corrupt native files and must
        # never emit a successful inspection JSON for them. Restore each file
        # before proceeding, so the retained raw bundle remains reproducible.
        corruptions = []
        for suffix in ("BPgens","BPres","BPcpx"):
            path = bundle/"raw"/("16_"+suffix)
            original = path.read_bytes()
            corruptions.append(("truncated-"+suffix,path,original,original[:-1]))
        path = bundle/"raw/16_BPgens"
        original = path.read_bytes()
        corruptions.append(("extra-BPgens",path,original,original+b"garbage"))
        bad_rank = bytearray(original)
        struct.pack_into("=i",bad_rank,4,struct.unpack_from("=i",original,4)[0]+1)
        corruptions.append(("wrong-cofree-rank",path,original,bytes(bad_rank)))
        for label,path,original,bad in corruptions:
            with self.subTest(corruption=label):
                output = root/(label+".json")
                try:
                    path.write_bytes(bad)
                    cmd = [str(NATIVE/"bp3_inspect"),"16","3","--output",str(output),"--bockstein-cutoff","2"]
                    result = subprocess.run(cmd,cwd=bundle/"raw",text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120)
                    (root/(label+".log")).write_text(result.stdout)
                    self.assertNotEqual(result.returncode,0,result.stdout[-4000:])
                    self.assertFalse(output.exists(),"invalid native data produced an inspection JSON")
                finally:
                    path.write_bytes(original)
        for label,extra in (("bad-cutoff",["--known-digits","3","--bockstein-cutoff","3"]),
                            ("bad-report-s",["--report-s-max","4"]),
                            ("bad-digits",["--known-digits","0"])):
            output = root/(label+".json")
            result = subprocess.run([str(NATIVE/"bp3_inspect"),"16","3","--output",str(output),*extra],
                                    cwd=bundle/"raw",text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120)
            (root/(label+".log")).write_text(result.stdout)
            self.assertNotEqual(result.returncode,0)
            self.assertFalse(output.exists())
        self.assertEqual(native_files_before,{p.name:runner.sha256(p) for p in (bundle/"raw").iterdir() if p.is_file()},"inspection must not mutate raw files")
        manifest = json.loads((bundle/"manifest.json").read_text())
        self.assertEqual(manifest["status"],"passed_bounded_modular_checks")
        self.assertEqual(len(manifest["commands"]),4)
        for name in ("complex.txt","complex.tex","chart.html","primitive-complex.svg"):
            self.assertGreater((bundle/"reports"/name).stat().st_size,100)
        # Degree-four source differential detects scalar 3, not a field reduction.
        c0 = next(c for c in initial["cochains"] if c["s"]==0)
        v1 = next(b for b in c0["basis"] if b["internal_t"]==4)
        differential = next(d for d in initial["differentials"] if d["source_s"]==0)
        row = next(r for r in differential["rows"] if r["source_index"]==v1["index"])
        self.assertEqual(len(row["terms"]),1)
        value = abs(int(row["terms"][0]["coefficient"]))
        self.assertEqual(value%3,0)
        self.assertNotEqual(value%9,0)
        v1cube = next(b for b in c0["basis"] if b["internal_t"]==12)
        cube_row = next(r for r in differential["rows"] if r["source_index"]==v1cube["index"])
        self.assertEqual(sorted(int(term["coefficient"]) for term in cube_row["terms"]),[9,27])
        c1 = next(c for c in initial["cochains"] if c["s"]==1)
        d1 = next(d for d in initial["differentials"] if d["source_s"]==1)
        for b in (b for b in c1["basis"] if b["internal_t"]==12):
            image = next(r for r in d1["rows"] if r["source_index"]==b["index"])
            expected = 9 if b["monomial_exponents"][0]==2 else -3
            self.assertEqual([int(term["coefficient"]) for term in image["terms"]],[expected])
        zero_args = runner.build_parser().parse_args(["--bin-dir",str(NATIVE),"--output-dir",str(root/"degree-zero"),"--max-degree","0","--max-s","0","--bockstein-cutoff","1","--open-browser","chrome"])
        with mock.patch.object(runner,"open_chart",side_effect=RuntimeError("test-only browser launch failure")), \
             contextlib.redirect_stderr(io.StringIO()):
            zero = runner.run_range(zero_args)
        zero_manifest = json.loads((zero/"manifest.json").read_text())
        self.assertEqual(zero_manifest["status"],"passed_bounded_modular_checks")
        self.assertEqual(zero_manifest["browser_open"]["status"],"failed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--bin-dir",type=Path)
    parser.add_argument("--output-parent",type=Path,default=ROOT/"tmp/step1-tests")
    options,remaining = parser.parse_known_args()
    NATIVE = options.bin_dir.resolve() if options.bin_dir else None
    OUTPUT_PARENT = options.output_parent.resolve()
    # unittest's decorator is evaluated before command-line options; adjust it here.
    NativeTests.__unittest_skip__ = NATIVE is None
    unittest.main(argv=[sys.argv[0],*remaining])
