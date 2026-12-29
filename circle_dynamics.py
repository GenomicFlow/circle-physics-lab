"""CircleDynamics: descriptive metrology for supplied inert ring-standard points."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import platform
import zipfile
from pathlib import Path
from dataclasses import dataclass

import numpy as np
import pandas as pd

VERSION = "0.1.1"
REQUIRED = {"time", "point_id", "order", "x", "y"}
METRICS = ("mean_radius", "radius_cv", "axis_ratio", "planarity_rms",
           "polygon_perimeter", "centroid_x", "centroid_y", "centroid_z")
MAX_ROWS = 100_000
MAX_FRAMES = 500
MAX_POINTS = 2_000

@dataclass(frozen=True)
class Observations:
    table: pd.DataFrame
    dimensions: tuple[str, ...]
    roster: tuple[str, ...]
    times: np.ndarray
    uncertainty: bool
    source_sha256: str

EXAMPLE_CSV = """time,point_id,order,x,y,sigma_x,sigma_y
0,A,0,1,0,0.02,0.02
0,B,1,0,1,0.02,0.02
0,C,2,-1,0,0.02,0.02
0,D,3,0,-1,0.02,0.02
1,A,0,1.1,0,0.02,0.02
1,B,1,,,,
1,C,2,-1.1,0,0.02,0.02
1,D,3,0,-1,0.02,0.02
"""
TEMPLATE_CSV = "time,point_id,order,x,y\n"
TEMPLATE_3D_CSV = "time,point_id,order,x,y,z\n"

def write_input_templates(directory: Path = Path("CircleDynamics_templates")) -> tuple[Path, ...]:
    """Write fictional example and empty 2D/3D headers without overwriting existing files."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, content in (("CircleDynamics-example.csv",EXAMPLE_CSV),
                          ("CircleDynamics-template.csv",TEMPLATE_CSV),("CircleDynamics-template-3d.csv",TEMPLATE_3D_CSV)):
        path = directory/name
        expected = content.encode()
        if path.exists() and path.read_bytes() != expected:
            raise FileExistsError(f"Refusing to overwrite changed template: {path}. Choose a new template directory.")
        if not path.exists():
            path.write_bytes(expected)
        paths.append(path)
    return tuple(paths)

def load_observations(data: bytes) -> Observations:
    """Parse UTF-8 comma CSV or tab TSV; blank coordinates mean missing, not zero."""
    if len(data) > 20 * 1024 * 1024:
        raise ValueError("CSV/TSV exceeds the 20 MiB prototype limit.")
    try:
        decoded = data.decode("utf-8-sig")
    except UnicodeError as exc:
        raise ValueError("Input must be UTF-8 text.") from exc
    if not decoded.strip() or decoded.lstrip().startswith(">"):
        raise ValueError("Expected a CSV/TSV coordinate table, not a FASTA sequence or empty file.")
    # Parse candidate headers rather than sniffing data values. Reject mixed/unsupported formats.
    selected = []
    try:
        for delimiter in (",", "\t"):
            header = next(csv.reader(io.StringIO(decoded),delimiter=delimiter,strict=True), [])
            if REQUIRED.issubset(header):
                selected.append((delimiter,header))
        if len(selected) != 1:
            raise ValueError("Use comma CSV or tab TSV with exact headers time, point_id, order, x, y (z optional); decimal point.")
        delimiter,header = selected[0]
        if len(set(header)) != len(header) or any(not h for h in header):
            raise ValueError("Headers must be nonempty and unique.")
        records = csv.reader(io.StringIO(decoded),delimiter=delimiter,strict=True)
        next(records)
        rows = []
        for record in records:
            if not record: continue
            if len(record) != len(header):
                raise ValueError(f"Row ending at line {records.line_num} has {len(record)} fields; expected {len(header)}.")
            rows.append(record)
            if len(rows)>MAX_ROWS:
                raise ValueError(f"Table must contain 1–{MAX_ROWS:,} rows.")
    except csv.Error as exc:
        raise ValueError(f"Invalid CSV/TSV quoting: {exc}") from exc
    if not rows:
        raise ValueError("Template contains headers only; fill it with measured coordinates first.")
    table=pd.DataFrame(rows,columns=header)
    dims = ("x", "y", "z") if "z" in table else ("x", "y")
    sigmas=tuple("sigma_"+d for d in dims)
    has_sigma=all(c in table for c in sigmas)
    if any(c.startswith("sigma_") for c in table.columns) and not has_sigma:
        raise ValueError("If coordinate uncertainties are provided, supply all sigma_x/y[/z] columns.")
    if "sigma_z" in table and len(dims)==2:
        raise ValueError("sigma_z requires a z coordinate column.")
    keep=["time","point_id","order",*dims,*sigmas] if has_sigma else ["time","point_id","order",*dims]
    table=table.loc[:,keep].copy()
    table["point_id"]=table["point_id"].str.strip()
    if table["point_id"].eq("").any() or table["point_id"].str.len().gt(120).any():
        raise ValueError("Point IDs must be nonempty and at most 120 characters.")
    for col in ["time","order",*dims,*(sigmas if has_sigma else ())]:
        raw=table[col].str.strip()
        blank=raw.eq("")
        try:
            values=pd.to_numeric(raw.mask(blank),errors="raise").astype(float)
        except Exception as exc:
            raise ValueError(f"Column {col} contains a nonnumeric value.") from exc
        if (~blank & ~np.isfinite(values)).any():
            raise ValueError(f"Column {col} contains a non-finite value.")
        if col in ("time","order") and blank.any():
            raise ValueError("Time and order cannot be blank.")
        table[col]=values
    if not ((table["order"]>=0)&(table["order"]==np.floor(table["order"]))&(table["order"]<MAX_POINTS)).all():
        raise ValueError(f"Order must be an integer from 0 to {MAX_POINTS-1}.")
    table["order"]=table["order"].astype(int)
    valid_count=table[list(dims)].notna().sum(axis=1)
    if ((valid_count!=0)&(valid_count!=len(dims))).any():
        raise ValueError("A missing observation must have all coordinate columns blank.")
    if has_sigma and table[list(sigmas)].lt(0).any().any():
        raise ValueError("Coordinate standard deviations must be nonnegative.")
    if table.duplicated(["time","point_id"]).any():
        raise ValueError("Duplicate point_id at the same time.")
    mapping=table[["point_id","order"]].drop_duplicates()
    if mapping["point_id"].duplicated().any() or mapping["order"].duplicated().any():
        raise ValueError("Each point ID must keep a unique, consistent order across all frames.")
    mapping=mapping.sort_values("order")
    if len(mapping)<3 or len(mapping)>MAX_POINTS or list(mapping["order"])!=list(range(len(mapping))):
        raise ValueError("The declared point roster needs at least 3 IDs, with contiguous order 0…N−1.")
    times=np.sort(table["time"].unique())
    if len(times)>MAX_FRAMES:
        raise ValueError(f"At most {MAX_FRAMES} distinct time frames are supported.")
    if not np.isfinite(table[list(dims)].to_numpy()).all(axis=1).any():
        raise ValueError("No complete coordinate observations found.")
    return Observations(table.sort_values(["time","order"]).reset_index(drop=True),dims,
                        tuple(mapping["point_id"]),times,has_sigma,hashlib.sha256(data).hexdigest())

def frame_arrays(obs: Observations,t: float):
    frame=obs.table[obs.table["time"]==t].set_index("point_id").reindex(obs.roster)
    coords=frame[list(obs.dimensions)].to_numpy(dtype=float)
    present=np.isfinite(coords).all(axis=1)
    sigma=frame[["sigma_"+d for d in obs.dimensions]].to_numpy(dtype=float) if obs.uncertainty else None
    return coords,present,sigma

def geometry_batch(points: np.ndarray, *, full_roster: bool) -> np.ndarray:
    """Vectorized descriptors for (draw, observed_point, dimension) arrays.

    Output order: mean_radius, radius_sample_cv, minor/major covariance axis ratio,
    plane RMS residual (3D only), complete ordered polygon perimeter, centroid xyz.
    """
    p=np.asarray(points,dtype=np.float64)
    if p.ndim!=3 or p.shape[-1] not in (2,3) or p.shape[1]<3 or not np.isfinite(p).all():
        raise ValueError("Geometry requires ≥3 finite 2D/3D points in each draw.")
    d=p.shape[-1]
    center=p.mean(axis=1)
    c=p-center[:,None,:]
    radius=np.linalg.norm(c,axis=2)
    mean=radius.mean(axis=1)
    radius_cv=np.divide(radius.std(axis=1,ddof=1),mean,
                        out=np.full(len(p),np.nan),where=mean>0)
    # Population covariance is centered on the measured points, not fitted to a physical model.
    covariance=np.einsum("bni,bnj->bij",c,c)/p.shape[1]
    eig=np.maximum(np.linalg.eigvalsh(covariance),0)
    major=eig[:,-1];minor=eig[:,-2]
    axis=np.sqrt(np.divide(minor,major,out=np.full(len(p),np.nan),where=major>0))
    plane=np.full(len(p),np.nan)
    if d==3 and p.shape[1]>=4:
        plane=np.where(minor>0,np.sqrt(eig[:,0]),np.nan)
    perimeter=np.linalg.norm(np.roll(p,-1,axis=1)-p,axis=2).sum(axis=1) if full_roster else np.full(len(p),np.nan)
    z=center[:,2] if d==3 else np.full(len(p),np.nan)
    return np.column_stack([mean,radius_cv,axis,plane,perimeter,center[:,0],center[:,1],z])

def analyze(obs: Observations, *, min_coverage: float=.75, draws: int=200, seed: int=20261229) -> pd.DataFrame:
    """Per-frame descriptive metrics; conditional uncertainty from supplied SDs."""
    if not (0 < min_coverage <= 1):
        raise ValueError("Minimum coverage must be within (0,1].")
    if not isinstance(seed,int) or seed<0:
        raise ValueError("Seed must be a nonnegative integer.")
    if not isinstance(draws,int) or not (0<=draws<=500) or (0<draws<40):
        raise ValueError("Use 0 draws (off), or an integer from 40 to 500.")
    rows=[]
    for j,t in enumerate(obs.times):
        coords,present,sigma=frame_arrays(obs,t)
        n=int(present.sum());total=len(obs.roster);fraction=n/total
        row={"time":float(t),"n_observed":n,"n_expected":total,"coverage_fraction":fraction,
             "geometry_status":"ok" if n>=3 and fraction>=min_coverage else "insufficient_coverage",
             "uncertainty_status":"not_computed"}
        for k in METRICS: row[k]=row[k+"_lo"]=row[k+"_hi"]=np.nan
        if row["geometry_status"]!="ok":
            rows.append(row);continue
        point_values=coords[present]
        full=n==total
        metrics=geometry_batch(point_values[None,:,:],full_roster=full)[0]
        row.update(zip(METRICS,metrics))
        row["uncertainty_status"]="disabled" if draws==0 else "not_supplied"
        if draws and sigma is not None:
            v=sigma[present]
            if np.isfinite(v).all():
                rng=np.random.default_rng(np.random.SeedSequence([seed,j]))
                noise=rng.normal(size=(draws,*point_values.shape))*v[None,:,:]
                samples=geometry_batch(point_values[None,:,:]+noise,full_roster=full)
                for k,metric in enumerate(METRICS):
                    finite=samples[:,k][np.isfinite(samples[:,k])]
                    # Require all draws to define the metric; do not hide degeneracies.
                    if len(finite)==draws and np.isfinite(row[metric]):
                        row[metric+"_lo"],row[metric+"_hi"]=np.quantile(finite,[.025,.975])
                row["uncertainty_status"]="conditional_95_interval"
            else: row["uncertainty_status"]="missing_coordinate_SD"
        rows.append(row)
    return pd.DataFrame(rows)

def synthetic_demo(*, dimensions: int=3, frames: int=24, points: int=72, seed: int=20261229) -> bytes:
    """Invented non-biological coordinates, intentionally incomplete at some times."""
    if dimensions not in (2,3) or not (6<=frames<=48) or not (12<=points<=144):
        raise ValueError("Demo dimensions 2/3, frames 6–48, points 12–144.")
    rng=np.random.default_rng(seed)
    phase=np.linspace(0,2*np.pi,points,endpoint=False)
    rows=[]
    for j in range(frames):
        t=float(j)
        # Decorative periodic variation in dimensions; not a physical simulation.
        a=10+0.9*np.sin(t*.28); b=8+0.7*np.cos(t*.32)
        px=a*np.cos(phase);py=b*np.sin(phase)
        pz=.3*np.sin(2*phase+t*.2)
        tilt=.17*np.sin(t*.23)
        position=np.column_stack([px+0.09*t,py*np.cos(tilt)-pz*np.sin(tilt),py*np.sin(tilt)+pz*np.cos(tilt)])
        position=position[:,:dimensions]+rng.normal(0,.075,(points,dimensions))
        missing=(set(range(points//3)) if j==frames//2 else
                 set(rng.choice(points,max(1,points//15),replace=False)) if j%5==2 else set())
        for i,p in enumerate(position):
            row={"time":t,"point_id":f"P{i:03d}","order":i}
            for d,coord in enumerate(("x","y","z")[:dimensions]):
                row[coord]=None if i in missing else float(p[d])
                row["sigma_"+coord]=.075
            rows.append(row)
    return pd.DataFrame(rows).to_csv(index=False,float_format="%.8g").encode("utf-8")

def build_figures(obs: Observations, metrics: pd.DataFrame, *, unit: str="a.u.", time_unit: str="frame") -> tuple:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    # Plot supplied coordinate points. Connect adjacent roster indices only, never bridge missing points.
    three=len(obs.dimensions)==3
    all_p=obs.table[list(obs.dimensions)].to_numpy(dtype=float)
    good=np.isfinite(all_p).all(axis=1);all_p=all_p[good]
    lo=all_p.min(axis=0);hi=all_p.max(axis=0);pad=np.maximum((hi-lo)*.08,.1)
    def frame_traces(t):
        coords,present,_=frame_arrays(obs,t)
        edge=[]
        for i in range(len(present)):
            k=(i+1)%len(present)
            if present[i] and present[k]:edge.extend((coords[i],coords[k],[None]*coords.shape[1]))
        visible=coords[present]; ids=np.array(obs.roster,dtype=object)[present].tolist()
        displayed_edges=list(zip(*edge)) if edge else [[],[]]+([[]] if three else [])
        common=dict(mode="lines",line=dict(color="#5ce5da",width=4),name="Adjacent observed pairs",hoverinfo="skip")
        point_props=dict(mode="markers",marker=dict(color="#a8d7ff",size=5),name="Observed points",
                         text=ids,hovertemplate="%{text}<extra></extra>")
        if three:
            return [go.Scatter3d(x=displayed_edges[0],y=displayed_edges[1],z=displayed_edges[2],**common),
                    go.Scatter3d(x=visible[:,0],y=visible[:,1],z=visible[:,2],**point_props)]
        return [go.Scattergl(x=displayed_edges[0],y=displayed_edges[1],**common),
                go.Scattergl(x=visible[:,0],y=visible[:,1],**point_props)]
    stride=max(1,int(np.ceil(len(obs.times)/80)))
    selected=obs.times[::stride];selected=np.unique(np.r_[selected,obs.times[-1]])
    frame_labels=[f"{t:.8g}" for t in selected]
    # Unique frame keys even when human-formatted timestamps are equal.
    frame_names=[f"frame{i}" for i in range(len(selected))]
    fig=go.Figure(data=frame_traces(selected[0]))
    fig.frames=[go.Frame(data=frame_traces(t),name=name,traces=[0,1])
                for t,name in zip(selected,frame_names)]
    fig.update_layout(title="CircleDynamics · observed inert ring-standard coordinates",
                      template="plotly_dark",paper_bgcolor="#0b1321",plot_bgcolor="#101d2e",height=650,
                      legend=dict(orientation="h",y=1.04),margin=dict(l=25,r=25,t=105,b=40),
                      sliders=[dict(active=0,currentvalue={"prefix":f"Time ({time_unit}): "},pad={"t":22},
                                    steps=[dict(label=l,method="animate",args=[[name],
                                    dict(mode="immediate",frame=dict(duration=0,redraw=True),transition=dict(duration=0))])
                                           for l,name in zip(frame_labels,frame_names)])],
                      updatemenus=[dict(type="buttons",direction="left",x=.0,y=0,xanchor="left",yanchor="top",showactive=False,
                                  buttons=[dict(label="Play",method="animate",args=[None,dict(frame=dict(duration=170,redraw=True),transition=dict(duration=0),fromcurrent=True)]),
                                           dict(label="Pause",method="animate",args=[[None],dict(mode="immediate",frame=dict(duration=0,redraw=False),transition=dict(duration=0))])])])
    if three:
        fig.update_layout(scene=dict(aspectmode="data",xaxis=dict(title=f"x ({unit})",range=[lo[0]-pad[0],hi[0]+pad[0]]),
          yaxis=dict(title=f"y ({unit})",range=[lo[1]-pad[1],hi[1]+pad[1]]),
          zaxis=dict(title=f"z ({unit})",range=[lo[2]-pad[2],hi[2]+pad[2]]),camera=dict(eye=dict(x=1.35,y=1.35,z=1.1))))
    else:
        fig.update_xaxes(title=f"x ({unit})",range=[lo[0]-pad[0],hi[0]+pad[0]])
        fig.update_yaxes(title=f"y ({unit})",range=[lo[1]-pad[1],hi[1]+pad[1]],scaleanchor="x",scaleratio=1)
    specs=[("mean_radius",f"Mean observed centroid distance ({unit})","#5ce5da"),
           ("radius_cv","Radial dispersion (CV)","#a9b5ff"),
           ("axis_ratio","Covariance minor/major axis ratio","#f6c575"),
           ("planarity_rms" if three else "polygon_perimeter",f"Plane RMS residual ({unit})" if three else f"Complete polygon perimeter ({unit})","#f5a1c8"),
           ("polygon_perimeter",f"Complete ordered polygon perimeter ({unit})","#ff9f70"),
           ("coverage_fraction","Observed roster fraction","#90d774")] if three else [
           ("mean_radius",f"Mean observed centroid distance ({unit})","#5ce5da"),
           ("radius_cv","Radial dispersion (CV)","#a9b5ff"),
           ("axis_ratio","Covariance minor/major axis ratio","#f6c575"),
           ("polygon_perimeter",f"Complete ordered polygon perimeter ({unit})","#ff9f70"),
           ("coverage_fraction","Observed roster fraction","#90d774")]
    dashboard=make_subplots(rows=len(specs),cols=1,shared_xaxes=True,
                             subplot_titles=[s[1] for s in specs],vertical_spacing=.045)
    x=metrics.time.to_numpy()
    for i,(k,title,color) in enumerate(specs,1):
        if k+"_lo" in metrics and metrics[k+"_lo"].notna().any():
            # Separate contiguous finite spans; gaps are never interpolated.
            ok=np.isfinite(metrics[k+"_lo"].to_numpy())&np.isfinite(metrics[k+"_hi"].to_numpy())
            starts=np.flatnonzero(ok&~np.r_[False,ok[:-1]])
            ends=np.flatnonzero(ok&~np.r_[ok[1:],False])+1
            for a,b in zip(starts,ends):
                if b-a==1:
                    dashboard.add_trace(go.Scatter(x=[x[a],x[a]],y=[metrics[k+"_lo"].iloc[a],metrics[k+"_hi"].iloc[a]],mode="lines",line=dict(color="rgba(135,184,220,.7)",width=2),showlegend=False,hoverinfo="skip"),row=i,col=1)
                else:
                    dashboard.add_trace(go.Scatter(x=x[a:b],y=metrics[k+"_lo"].iloc[a:b],mode="lines",line=dict(width=0),showlegend=False,hoverinfo="skip"),row=i,col=1)
                    dashboard.add_trace(go.Scatter(x=x[a:b],y=metrics[k+"_hi"].iloc[a:b],mode="lines",line=dict(width=0),fill="tonexty",fillcolor="rgba(135,184,220,.18)",showlegend=False,hoverinfo="skip"),row=i,col=1)
        dashboard.add_trace(go.Scatter(x=x,y=metrics[k],mode="lines+markers",connectgaps=False,name=title,
                          line=dict(color=color,width=2),marker=dict(size=5),showlegend=False),row=i,col=1)
    dashboard.update_layout(template="plotly_dark",paper_bgcolor="#0b1321",plot_bgcolor="#101d2e",
                            title="Geometry over observed time · no imputation",height=210*len(specs)+100,
                            margin=dict(l=65,r=25,t=90,b=50))
    dashboard.update_xaxes(title=f"Time ({time_unit})",row=len(specs),col=1)
    return fig,dashboard

def export_static_summary(obs: Observations, metrics: pd.DataFrame, output: Path, *, unit: str, time_unit: str):
    """High-quality vector summary; no screenshot or WebGL rendering required."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    three=len(obs.dimensions)==3
    specs=[("mean_radius",f"Mean centroid distance ({unit})","#007d85"),
           ("radius_cv","Radial dispersion (CV)","#5468b7"),
           ("axis_ratio","Covariance minor/major axis ratio","#a96a19"),
           ("polygon_perimeter",f"Complete ordered polygon perimeter ({unit})","#cc6666"),
           ("coverage_fraction","Observed roster fraction","#388543")]
    if three:specs.insert(3,("planarity_rms",f"Plane RMS residual ({unit})","#a04983"))
    outputs=[]
    with plt.rc_context({"font.family":"DejaVu Sans","font.size":10.5,"axes.spines.top":False,
                         "axes.spines.right":False,"svg.fonttype":"none","pdf.fonttype":42}):
        f,axes=plt.subplots(3,2,figsize=(11,9),layout="constrained")
        x=metrics.time.to_numpy()
        for ax,(key,title,color) in zip(axes.flat,specs):
            y=metrics[key].to_numpy(dtype=float)
            ax.plot(x,y,"o-",color=color,ms=3.0,lw=1.4)
            if key+"_lo" in metrics:
                lo=metrics[key+"_lo"].to_numpy(dtype=float);hi=metrics[key+"_hi"].to_numpy(dtype=float)
                ax.fill_between(x,lo,hi,where=np.isfinite(lo)&np.isfinite(hi),color=color,alpha=.16)
                ok=np.isfinite(lo)&np.isfinite(hi)
                isolated=ok&~np.r_[False,ok[:-1]]&~np.r_[ok[1:],False]
                ax.vlines(x[isolated],lo[isolated],hi[isolated],color=color,alpha=.45,lw=1)
            ax.set_title(title,loc="left",weight="bold",fontsize=11)
            ax.set_xlabel(f"Time ({time_unit})");ax.grid(axis="y",alpha=.22)
            if key=="coverage_fraction":ax.set_ylim(-.03,1.03)
        for ax in list(axes.flat)[len(specs):]:ax.set_visible(False)
        f.suptitle("CircleDynamics | Observed geometry",fontsize=18,fontweight="bold")
        f.supxlabel("Conditional uncertainty bands where supplied; missing estimates remain gaps.",fontsize=9)
        for ext in ("svg","pdf","png"):
            p=Path(output)/f"geometry_summary.{ext}"
            f.savefig(p,dpi=300,bbox_inches="tight")
            outputs.append(p)
        plt.close(f)
    return outputs

def export_results(obs: Observations, metrics: pd.DataFrame, figures: tuple, output: Path, *,
                   source: str, unit: str, time_unit: str, min_coverage: float, draws: int,seed: int):
    import plotly
    import matplotlib
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    metadata={"tool":"CircleDynamics","version":VERSION,"scope":"Descriptive inert ring-standard coordinates only",
      "source":source,"input_sha256":obs.source_sha256,"dimensions":list(obs.dimensions),"units":unit,
      "time_units":time_unit,"expected_points_from_input_roster":len(obs.roster),"time_frames":len(obs.times),
      "min_coverage":min_coverage,"uncertainty_draws":draws,"seed":seed,
      "uncertainty_model":"Independent Gaussian perturbations using supplied coordinate SD; conditional 2.5–97.5 percentiles only. No sampling or systematic-error model.",
      "coverage_policy":"No imputation; partial-frame features describe observed points only. Perimeter requires full supplied roster.",
      "python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__,"plotly":plotly.__version__,"matplotlib":matplotlib.__version__,
      "citation":"GenomicFlow. CircleDynamics (experimental software, 2026)."}
    files=[]
    path=output/"metrics.csv";metrics.to_csv(path,index=False,na_rep="");files.append(path)
    path=output/"provenance.json";path.write_text(json.dumps(metadata,indent=2),encoding="utf-8");files.append(path)
    for name,figure in zip(("observed_geometry.html","time_series.html"),figures):
        path=output/name;figure.write_html(path,include_plotlyjs=True,full_html=True,auto_play=False);files.append(path)
    files.extend(export_static_summary(obs,metrics,output,unit=unit,time_unit=time_unit))
    archive=output/"CircleDynamics_results.zip"
    with zipfile.ZipFile(archive,"w",compression=zipfile.ZIP_DEFLATED) as z:
        for path in files:z.write(path,path.name)
    return archive
