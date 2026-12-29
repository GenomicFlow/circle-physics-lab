import json, unittest, tempfile
from pathlib import Path
import pandas as pd
NS={}
nb=json.loads(Path(__file__).with_name("TopoTruth.ipynb").read_text())
exec("".join(nb["cells"][1]["source"]),NS)
exec("".join(nb["cells"][3]["source"]),NS)
analyze=NS["analyze"];wilson=NS["wilson"];load_csv=NS["load_csv"];demo=NS["fictional_demo"]
class Tests(unittest.TestCase):
    def frame(self,ref,obs): return pd.DataFrame({"record_id":[str(i) for i in range(len(ref))],"reference":ref,"observation":obs})
    def test_exact_counts(self):
        r=analyze(self.frame(["closed","open","closed","open",""],["closed","closed","abstain","","open"]))
        self.assertEqual(r["matrix"].values.tolist(),[[1,0,1,0],[1,0,0,1]])
        self.assertEqual(r["summary"]["known_references"],4);self.assertEqual(r["summary"]["missing_references"],1)
        self.assertEqual(r["summary"]["correct_decisions"],1)
    def test_denominators(self):
        r=analyze(self.frame(["closed","open"],["abstain",""]))
        m=r["metrics"].set_index("metric")
        self.assertEqual(m.loc["decision coverage","estimate"],0)
        self.assertTrue(pd.isna(m.loc["agreement among decisions","estimate"]))
        self.assertEqual(m.loc["correct decisions / all known references","denominator"],2)
    def test_no_truth(self):
        r=analyze(self.frame([""],["closed"]))
        self.assertEqual(r["summary"]["known_references"],0)
        self.assertTrue(r["metrics"].estimate.isna().all())
    def test_wilson(self):
        p,lo,hi=wilson(5,10);self.assertAlmostEqual(p,.5);self.assertAlmostEqual(lo,.236593,places=5);self.assertAlmostEqual(hi,.763407,places=5)
        self.assertEqual(wilson(0,0),(None,None,None))
    def test_bad_labels(self):
        with self.assertRaises(ValueError):analyze(self.frame(["closed"],["unknown"]))
    def test_duplicate_ids(self):
        d=self.frame(["closed","open"],["closed","open"]);d["record_id"]="one"
        with self.assertRaises(ValueError):analyze(d)
    def test_invalid_csv(self):
        with tempfile.TemporaryDirectory() as b:
            p=Path(b)/"d.csv"
            p.write_text("record_id,reference,observation\nx,open,closed,extra\n")
            with self.assertRaises(ValueError):load_csv(p)
    def test_tsv(self):
        with tempfile.TemporaryDirectory() as b:
            p=Path(b)/"standards.tsv"
            p.write_text("record_id\treference\tobservation\tinstrument\nx\tclosed\tclosed\tA\ny\topen\t\tB\n")
            self.assertEqual(analyze(load_csv(p))["summary"]["decisions"],1)
    def test_wrong_delimiter_or_extension(self):
        with tempfile.TemporaryDirectory() as b:
            p=Path(b)/"invalid.tsv";p.write_text("record_id,reference,observation\nx,closed,closed\n")
            with self.assertRaisesRegex(ValueError,"delimiter"):load_csv(p)
            p=Path(b)/"invalid.fasta";p.write_text(">unused\n")
            with self.assertRaisesRegex(ValueError,"FASTA"):load_csv(p)
    def test_templates(self):
        with tempfile.TemporaryDirectory() as b:
            template, example=NS["write_templates"](b)
            self.assertEqual(template.read_text().strip(),"record_id,reference,observation,instrument")
            self.assertEqual(load_csv(template).shape,(0,4))
            self.assertEqual(analyze(load_csv(example))["summary"]["known_references"],48)
            self.assertTrue(all(x.startswith("FICTIONAL-") for x in load_csv(example).record_id))
    def test_strata(self):
        r=analyze(demo());self.assertEqual(r["summary"]["total_rows"],49)
        self.assertEqual(r["summary"]["known_references"],48)
        self.assertEqual(r["summary"]["decisions"],39)
        self.assertEqual(r["summary"]["correct_decisions"],33)
        self.assertEqual(r["strata_summary"]["known_references"].sum(),48)
    def test_svg(self):
        r=analyze(demo())
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/"a.svg"; NS["export_svg"](r,p)
            x=p.read_text();self.assertIn("<svg",x);self.assertIn("<text",x)
if __name__=="__main__":unittest.main()
