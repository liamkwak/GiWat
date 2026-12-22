"""Public-data regression. Set GIWAT_DB to a directory populated by giwat.py fetch."""

import contextlib
import csv
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

import giwat
from examples.compare import compare, load_reference, strip

DB = os.getenv("GIWAT_DB")


@unittest.skipUnless(DB, "set GIWAT_DB to the four cached mmCIF files")
class PublicExample(unittest.TestCase):
    def test_withheld_1omw(self):
        original = Path(DB) / "1OMW.cif"
        with tempfile.TemporaryDirectory() as tmp:
            dry = Path(tmp) / "dry.cif"
            out = Path(tmp) / "out"
            cols, water = load_reference(original)
            strip(cols, water, dry)
            self.assertFalse(any(a.water for a in giwat.read_model(dry).atoms))
            giwat.main(
                [
                    "predict",
                    "--db",
                    DB,
                    "--target",
                    str(dry),
                    "--chains",
                    "beta=B",
                    "--out",
                    str(out),
                ]
            )
            run = json.loads((out / "run.json").read_text())
            self.assertNotIn("1OMW", [r["pdb"] for r in run["reference_runs"]])
            self.assertEqual(run["counts"]["candidates"], 14)
            with (out / "sites.csv").open() as f:
                sites = list(csv.DictReader(f))
            self.assertEqual(
                {r["sources"] for r in sites},
                {
                    "6CRK:B:474 1GP2:B:415",
                    "6CRK:B:477 1GP2:B:352",
                    "6CRK:B:506 1GP2:B:402",
                    "6CRK:B:551 1GP2:B:430",
                },
            )
            self.assertTrue(all(r["support"] == "2" for r in sites))
            self.assertEqual(sum(r["check_PDBs"] == "1TBG" for r in sites), 3)
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                compare(cols, water, out / "sites.pdb")
            self.assertIn("1/4 predictions", buf.getvalue())
            self.assertIn("B341  0.346 Å", buf.getvalue())

    def test_self_template_excluded(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            buf = io.StringIO()
            with contextlib.redirect_stderr(buf), self.assertRaises(SystemExit):
                giwat.main(
                    [
                        "predict",
                        "--db",
                        DB,
                        "--target",
                        str(Path(DB) / "1GP2.cif"),
                        "--chains",
                        "beta=B",
                        "--out",
                        str(out),
                        "--no-checks",
                    ]
                )
            self.assertIn("only 1 eligible", buf.getvalue())
            self.assertFalse(out.exists())
