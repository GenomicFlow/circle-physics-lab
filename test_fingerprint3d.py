import unittest, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import fingerprint3d as f

class GeometryTests(unittest.TestCase):
    def setUp(self):
        t=np.arange(128)*2*np.pi/128
        self.circle=np.c_[np.cos(t),np.sin(t),np.zeros(len(t))]
    def test_exact_circle(self):
        d=f.descriptors(self.circle)
        self.assertAlmostEqual(d["rg"],1)
        self.assertAlmostEqual(d["axis_ratio_21"],1)
        self.assertAlmostEqual(d["axis_ratio_31"],0)
        self.assertAlmostEqual(d["anisotropy"],.25)
    def test_ellipse(self):
        d=f.descriptors(self.circle*[2,1,1])
        self.assertAlmostEqual(d["rg"],np.sqrt(2.5))
        self.assertAlmostEqual(d["axis_ratio_21"],.5)
    def test_invariance(self):
        q,_=np.linalg.qr(np.random.default_rng(42).normal(size=(3,3)))
        a=f.descriptors(self.circle)
        b=f.descriptors(self.circle[::-1]@q + [1.3, 5, -12])
        for k in f.METRICS: self.assertAlmostEqual(a[k],b[k],places=7)
    def test_scale(self):
        a=f.descriptors(self.circle);b=f.descriptors(self.circle*2)
        self.assertAlmostEqual(2*a["rg"],b["rg"])
        for k in f.METRICS[1:]: self.assertAlmostEqual(a[k],b[k])
    def test_invalid(self):
        for a in [np.ones((4,3)),np.ones((3,3)),np.ones((5,2)),np.full((5,3),float("nan"))]:
            with self.assertRaises(ValueError): f.descriptors(a)
    def test_groups_and_ci(self):
        d=f.fictional_demo();r,o,s=f.analyze(d,n_boot=400)
        self.assertEqual(len(r),20); self.assertEqual(len(o),10)
        self.assertTrue(o["rg_repeat_sd"].notna().all())
        self.assertTrue((s.n_objects==5).all())
        self.assertTrue((s.ci95_high>=s.ci95_low).all())
        _,_,s2=f.analyze(d,n_boot=400)
        pd.testing.assert_frame_equal(s,s2)
    def test_repeat_not_object(self):
        d=f.fictional_demo();d=d[d.object_id.isin(["circle1","ellipse1"])]
        r,o,s=f.analyze(d,n_boot=200)
        self.assertEqual(len(r),4);self.assertEqual(len(o),2)
        self.assertTrue(s.ci95_low.isna().all())
    def test_schema(self):
        d=f.fictional_demo()
        with self.assertRaises(ValueError):f.validate(d.drop(columns="x"))
        with self.assertRaises(ValueError):f.validate(pd.concat([d,d.iloc[[0]]]))
        d.loc[0,"group"]="=formula"
        with self.assertRaises(ValueError): f.validate(d)
    def test_input_templates(self):
        with tempfile.TemporaryDirectory() as p:
            schema,example=f.write_input_templates(p)
            self.assertEqual(schema.read_text().strip(),",".join(f.REQUIRED))
            data=f.load_table(example)
            self.assertEqual(len(data),2560)
            self.assertEqual(data.object_id.nunique(),10)
            self.assertTrue(data.group.str.startswith("Fictional ").all())
            with self.assertRaisesRegex(ValueError,"only headers"):f.load_table(schema)
    def test_tsv_and_label_preservation(self):
        with tempfile.TemporaryDirectory() as p:
            tf=Path(p)/"measurement.tsv"
            d=f.fictional_demo().iloc[:8].copy()
            d["object_id"]="0001";d["repeat_id"]="NA"
            d.to_csv(tf,index=False,sep="\t",encoding="utf-8-sig")
            actual=f.load_table(tf)
            self.assertEqual(actual.object_id.iloc[0],"0001")
            self.assertEqual(actual.repeat_id.iloc[0],"NA")
            self.assertEqual(len(actual),8)
            np.testing.assert_allclose(actual[["x","y","z"]],d[["x","y","z"]])
    def test_table_rejects_sequences_and_malformed_rows(self):
        with tempfile.TemporaryDirectory() as p:
            for name,body in [("x.fasta",">test\nACGT\n"),("x.gbk","LOCUS TEST"),("x.csv",">test\nACGT\n"),("x.csv","LOCUS TEST")]:
                path=Path(p)/name;path.write_text(body)
                with self.assertRaisesRegex(ValueError,"FASTA|GenBank"):f.load_table(path)
            path=Path(p)/"x.csv"
            path.write_text(",".join(f.REQUIRED)+",group\n")
            with self.assertRaisesRegex(ValueError,"unique"):f.load_table(path)
            path.write_text(",".join(f.REQUIRED)+"\na,b,c,d,1,2,3,EXTRA\n")
            with self.assertRaisesRegex(ValueError,"Malformed"):f.load_table(path)
    def test_export(self):
        import matplotlib.pyplot as plt
        with tempfile.TemporaryDirectory() as p:
            rep,obj,summ,fig=f.export_all(f.fictional_demo(),p,n_boot=200)
            files=list(Path(p).glob("*"))
            self.assertEqual(len(files),7)
            html=(Path(p)/"interactive_clouds.html").read_text()
            self.assertIn("FICTIONAL GEOMETRY",html)
            self.assertIn("pointermove",html)
            svg=(Path(p)/"geometry_summary.svg").read_text()
            self.assertIn("<text",svg);self.assertNotIn("<image",svg)
            plt.close(fig)
if __name__=="__main__":unittest.main()
