import io
import unittest
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from circle_dynamics import (load_observations,geometry_batch,analyze,synthetic_demo,
                             frame_arrays,build_figures,METRICS,write_input_templates, EXAMPLE_CSV)

def ideal_ring(d=3,n=32,r=5.,sigma=0.,missing=(),time=0):
    a=np.linspace(0,2*np.pi,n,endpoint=False)
    coordinates=np.column_stack([r*np.cos(a),r*np.sin(a),np.zeros(n)])[:,:d]
    rows=[]
    for i,coords in enumerate(coordinates):
        q={"time":time,"point_id":f"id{i}","order":i}
        for dim,value in zip(("x","y","z")[:d],coords):
            q[dim]=None if i in missing else value
            if sigma is not None:q["sigma_"+dim]=sigma
        rows.append(q)
    return pd.DataFrame(rows).to_csv(index=False).encode()

class DynamicsTests(unittest.TestCase):
    def test_exact_circle_and_zero_sigma(self):
        obs=load_observations(ideal_ring())
        row=analyze(obs,draws=40).iloc[0]
        self.assertAlmostEqual(row.mean_radius,5)
        self.assertAlmostEqual(row.radius_cv,0)
        self.assertAlmostEqual(row.axis_ratio,1)
        self.assertAlmostEqual(row.planarity_rms,0)
        self.assertAlmostEqual(row.polygon_perimeter,2*32*5*np.sin(np.pi/32))
        self.assertEqual(row.uncertainty_status,"conditional_95_interval")
        self.assertAlmostEqual(row.mean_radius_lo,row.mean_radius_hi)
        self.assertAlmostEqual(row.mean_radius_lo,5)

    def test_rigid_transform_and_ellipse(self):
        a=np.linspace(0,2*np.pi,36,endpoint=False)
        p=np.column_stack([7*np.cos(a),3*np.sin(a),np.zeros(36)])
        angle=.83
        rotation=np.array([[np.cos(angle),0,np.sin(angle)],[0,1,0],[-np.sin(angle),0,np.cos(angle)]])
        q=p@rotation+[100,-20,4]
        values=geometry_batch(np.stack([p,q]),full_roster=True)
        np.testing.assert_allclose(values[0,:5],values[1,:5],atol=1e-6)
        self.assertAlmostEqual(values[0,2],3/7)
        np.testing.assert_allclose(values[1,5:], [100,-20,4],atol=1e-10)

    def test_missing_data_and_edges(self):
        obs=load_observations(ideal_ring(missing=(2,3)))
        out=analyze(obs,draws=40)
        self.assertEqual(out.n_observed.iloc[0],30)
        self.assertTrue(np.isnan(out.polygon_perimeter.iloc[0]))
        self.assertEqual(out.geometry_status.iloc[0],"ok")
        fig,_=build_figures(obs,out)
        # 32 potential cyclic edges, 3 touching the two adjacent missing points are absent.
        self.assertEqual(len(fig.data[0].x),29*3)
        self.assertEqual(len(fig.data[1].x),30)
        insufficient=analyze(load_observations(ideal_ring(missing=tuple(range(20)))),draws=0)
        self.assertEqual(insufficient.geometry_status.iloc[0],"insufficient_coverage")
        self.assertTrue(np.isnan(insufficient.mean_radius.iloc[0]))

    def test_2d_and_absent_uncertainty(self):
        obs=load_observations(ideal_ring(d=2,sigma=None))
        out=analyze(obs,draws=40)
        self.assertTrue(np.isnan(out.planarity_rms.iloc[0]))
        self.assertTrue(np.isnan(out.centroid_z.iloc[0]))
        self.assertEqual(out.uncertainty_status.iloc[0],"not_supplied")
        fig,dash=build_figures(obs,out)
        self.assertEqual(fig.data[0].type,"scattergl")
        self.assertEqual(len(dash.data),5)

    def test_model_uncertainty_reproducibility(self):
        obs=load_observations(ideal_ring(sigma=.1))
        a=analyze(obs,draws=80,seed=1);b=analyze(obs,draws=80,seed=1)
        pd.testing.assert_frame_equal(a,b)
        self.assertLess(a.mean_radius_lo.iloc[0],a.mean_radius_hi.iloc[0])
        table=pd.read_csv(io.BytesIO(ideal_ring(sigma=.1)))
        table.loc[0,"sigma_z"]=np.nan
        out=analyze(load_observations(table.to_csv(index=False).encode()),draws=40)
        self.assertEqual(out.uncertainty_status.iloc[0],"missing_coordinate_SD")
        self.assertTrue(np.isnan(out.mean_radius_lo.iloc[0]))

    def test_invalid_inputs(self):
        base=pd.read_csv(io.BytesIO(ideal_ring(d=2)))
        def fail(table):
            with self.assertRaises(ValueError):load_observations(table.to_csv(index=False).encode())
        fail(pd.concat([base,base.iloc[:1]],ignore_index=True))
        fail(base.assign(order=0))
        fail(base.drop(columns="x"))
        fail(base.drop(columns="sigma_y"))
        fail(base.assign(sigma_x=-1))
        fail(base.assign(x=np.inf))
        fail(base.assign(order=-1))
        fail(base.assign(point_id=""))
        partial=base.copy();partial.loc[0,"x"]=np.nan;fail(partial)
        with self.assertRaises(ValueError):load_observations(b"time,point_id,order,x,y\n0,a,0,wat,1\n")

    def test_csv_tsv_and_templates(self):
        with tempfile.TemporaryDirectory() as folder:
            example,template2d,template3d=write_input_templates(Path(folder))
            self.assertEqual(example.read_bytes(),EXAMPLE_CSV.encode())
            self.assertEqual(write_input_templates(Path(folder)),(example,template2d,template3d))
            csv_obs=load_observations(example.read_bytes())
            self.assertEqual(csv_obs.dimensions,("x","y"))
            self.assertEqual(len(csv_obs.times),2)
            tsv=example.read_text().replace(",", "\t").encode()
            tsv_obs=load_observations(tsv)
            pd.testing.assert_frame_equal(csv_obs.table,tsv_obs.table)
            pd.testing.assert_frame_equal(analyze(csv_obs,draws=40), analyze(tsv_obs,draws=40))
            for t in (template2d,template3d):
                with self.assertRaisesRegex(ValueError,"headers only"):
                    load_observations(t.read_bytes())
            example.write_text("changed")
            with self.assertRaises(FileExistsError):write_input_templates(Path(folder))

    def test_bad_delimiters_headers_rows(self):
        for content in (
            b"time;point_id;order;x;y\n0;A;0;1;2\n",
            b"time,point_id,order,x,y,x\n0,A,0,1,2,1\n",
            b"time,point_id,order,x,y\n0,A,0,1,2,extra\n",
            b"time,point_id,order,x,y\n0,A,0,1\n",
            b"time,point_id,order,x,y\n0,A,0,\"1,2\n",
            b"time,point_id,order,x,y\n0,A,0,1,2\n1,B,1,3,4,5\n",
            b">record\nACTG\n",
            b"\xff\x00"
        ):
            with self.subTest(content=content), self.assertRaises(ValueError):
                load_observations(content)

    def test_demo_reproducible_and_missing(self):
        a=synthetic_demo();self.assertEqual(a,synthetic_demo())
        obs=load_observations(a)
        self.assertEqual(len(obs.roster),72)
        self.assertEqual(len(obs.times),24)
        out=analyze(obs,draws=40)
        self.assertEqual(out.geometry_status.eq("insufficient_coverage").sum(),1)
        self.assertTrue(out.polygon_perimeter.isna().any())
        self.assertTrue(out.mean_radius_lo.notna().any())
        fig,dash=build_figures(obs,out)
        self.assertEqual(len(fig.frames),24)
        self.assertEqual(fig.data[0].type,"scatter3d")
        self.assertTrue(all(not tr.connectgaps for tr in dash.data if tr.mode=="lines+markers"))

if __name__=="__main__":
    unittest.main()
