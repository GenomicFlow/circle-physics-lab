"""Fingerprint 3D: descriptive statistics for observed inert-standard point clouds.

No sequence input, annotation, topology inference, physical simulation, or biological classification.
"""
from __future__ import annotations
import json
import csv
import re
from pathlib import Path
import numpy as np
import pandas as pd

VERSION = "0.1.1"
REQUIRED = ["group", "object_id", "repeat_id", "point_id", "x", "y", "z"]
METRICS = ["rg", "axis_ratio_21", "axis_ratio_31", "anisotropy"]
LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_. -]{0,63}\Z")
PALETTE = ["#008EAD","#B87C00","#6356B0","#507E5B","#B14C6F","#4572C4"]

def validate(data: pd.DataFrame) -> pd.DataFrame:
    """Strict schema; fail closed on missing values, duplicate keys and mixed groups."""
    if list(data.columns).count("group") != 1 or data.columns.duplicated().any():
        raise ValueError("CSV headers must be unique")
    if set(REQUIRED) - set(data.columns):
        raise ValueError("Required columns: " + ", ".join(REQUIRED))
    if len(data) == 0 or len(data) > 200_000:
        raise ValueError("Choose 1–200,000 rows")
    d = data[REQUIRED].copy()
    for c in REQUIRED[:4]:
        if d[c].isna().any():
            raise ValueError(f"{c}: missing identifiers")
        d[c] = d[c].astype(str)
        if not d[c].map(lambda v: bool(LABEL.fullmatch(v))).all():
            raise ValueError(f"{c}: use 1–64 safe ASCII letters/numbers/space/dot/hyphen/underscore, starting with letter or number")
    for c in REQUIRED[4:]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    a = d[["x","y","z"]].to_numpy(dtype=float)
    if not np.isfinite(a).all() or np.abs(a).max() > 1e100:
        raise ValueError("Coordinates must be finite numeric values with magnitude <= 1e100")
    if d.duplicated(["object_id","repeat_id","point_id"]).any():
        raise ValueError("Duplicate object/repeat/point identifiers")
    if (d.groupby("object_id").group.nunique() != 1).any():
        raise ValueError("Each object belongs to exactly one group")
    if d.group.nunique() > 12:
        raise ValueError("Maximum 12 groups per run")
    counts = d.groupby(["object_id","repeat_id"]).size()
    if counts.min() < 4:
        raise ValueError("Each repeat must provide at least 4 points")
    if len(counts) > 500:
        raise ValueError("Maximum 500 object-repeat clouds per run")
    return d

def load_table(path: str | Path) -> pd.DataFrame:
    """Read an already-observed coordinate CSV/TSV; no sequence data."""
    p=Path(path)
    ext=p.suffix.lower()
    if ext in {".fa",".fasta",".fna",".ffn",".fas",".gb",".gbk",".gbff",".genbank",".gz",".fsa"}:
        raise ValueError("This module accepts measured x/y/z tables only, not FASTA or GenBank. Physical 3D coordinates cannot be inferred from a sequence file.")
    if ext not in {".csv",".tsv"}:
        raise ValueError("Use a .csv (comma-separated) or .tsv (tab-separated) coordinate table")
    if p.stat().st_size>64*1024*1024:
        raise ValueError("Table is larger than 64 MiB; use a smaller authorized table")
    sep="," if ext==".csv" else "\t"
    try:
        with p.open(encoding="utf-8-sig",newline="") as stream:
            reader=csv.reader(stream,delimiter=sep,strict=True)
            header=next(reader,[])
            if header and (header[0].startswith(">") or header[0].upper().startswith("LOCUS ")):
                raise ValueError("Sequence file content detected; supply measured coordinate tables, not FASTA/GenBank")
            if len(header)!=len(set(header)):
                raise ValueError("CSV/TSV headers must be unique")
            if set(header)!=set(REQUIRED):
                raise ValueError("Table must contain exactly these columns: "+", ".join(REQUIRED))
            count=0
            for line,row in enumerate(reader,start=2):
                if not row:
                    continue
                count+=1
                if len(row)!=len(REQUIRED):
                    raise ValueError(f"Malformed table row {line}: expected {len(REQUIRED)} fields")
                if count>200_000:
                    raise ValueError("Choose at most 200,000 rows")
            if count==0:
                raise ValueError("Template contains only headers; add measured coordinate rows first")
    except (UnicodeDecodeError,csv.Error) as exc:
        raise ValueError("Invalid UTF-8 comma/tab-separated coordinate table") from exc
    return validate(pd.read_csv(p,sep=sep,encoding="utf-8-sig",keep_default_na=False,
                                dtype={k:"string" for k in REQUIRED[:4]},index_col=False))

def load_csv(path: str | Path) -> pd.DataFrame:
    """Backwards-compatible alias; accepts CSV and TSV."""
    return load_table(path)

def write_input_templates(directory: str | Path="fingerprint3d_templates"):
    """Generate an empty CSV schema and a fictional example before import."""
    out=Path(directory);out.mkdir(parents=True,exist_ok=True)
    schema=out/"Fingerprint3D-template.csv"
    demo=out/"Fingerprint3D-example.csv"
    pd.DataFrame(columns=REQUIRED).to_csv(schema,index=False)
    fictional_demo().to_csv(demo,index=False)
    return schema,demo

def descriptors(xyz: np.ndarray) -> dict:
    """Unweighted point-cloud covariance eigenspectrum; no reconstruction of connectivity.

    Each observed point has equal weight. Eigenvalues are descending, covariance uses
    divisor N. The metric definitions depend on sampling and calibration.
    """
    a = np.asarray(xyz, dtype=np.float64)
    if a.ndim != 2 or a.shape[1] != 3 or len(a) < 4 or not np.isfinite(a).all() or np.abs(a).max() > 1e100:
        raise ValueError("Expected finite N×3 coordinates, N >= 4")
    centered = a - a.mean(axis=0)
    scale = np.max(np.abs(centered))
    if scale == 0:
        raise ValueError("Degenerate cloud: all coordinates identical at stored precision")
    if scale < 1e-100:
        raise ValueError("Coordinate variation too small; rescale into suitable units")
    b = centered / scale
    eigen = np.linalg.eigvalsh((b.T @ b) / len(b))[::-1]
    eigen = np.maximum(eigen, 0)
    trace = float(eigen.sum())
    fractions = eigen / trace
    return {
        "n_points": len(a),
        "rg": float(scale * np.sqrt(trace)),
        "axis_ratio_21": float(np.sqrt(eigen[1] / eigen[0])),
        "axis_ratio_31": float(np.sqrt(eigen[2] / eigen[0])),
        "anisotropy": float(np.clip(1.5 * np.sum((fractions-1/3)**2),0,1)),
        "lambda1_fraction": float(fractions[0]),
        "lambda2_fraction": float(fractions[1]),
        "lambda3_fraction": float(fractions[2]),
    }

def analyze(data: pd.DataFrame, n_boot: int=2000, seed: int=20261229):
    """Object-level estimates (equal weight per acquisition) and descriptive percentile CIs.

    Repeat and point rows are never treated as independent object samples.
    Bootstrap intervals require >=3 objects/group; independent objects are assumed.
    """
    if not isinstance(n_boot, (int, np.integer)) or not 200 <= n_boot <= 20_000:
        raise ValueError("n_boot must be an integer between 200 and 20,000")
    d = validate(data)
    rows=[]
    for key, g in d.groupby(["group","object_id","repeat_id"], sort=True):
        try:
            values=descriptors(g[["x","y","z"]].to_numpy())
        except ValueError as exc:
            raise ValueError(f"{key}: {exc}") from exc
        rows.append(dict(zip(["group","object_id","repeat_id"],key)) | values)
    repeats=pd.DataFrame(rows)
    objects=repeats.groupby(["group","object_id"],as_index=False)[METRICS].mean()
    counts=repeats.groupby(["group","object_id"]).size().rename("n_repeats").reset_index()
    objects=objects.merge(counts,on=["group","object_id"],validate="one_to_one")
    repeat_sd = (repeats.groupby(["group","object_id"])[METRICS].std(ddof=1)
                 .rename(columns={m:m+"_repeat_sd" for m in METRICS}).reset_index())
    objects=objects.merge(repeat_sd,on=["group","object_id"],validate="one_to_one")
    summary=[]
    rng=np.random.default_rng(seed)
    for group, g in objects.groupby("group",sort=True):
        a=g[METRICS].to_numpy()
        n=len(a)
        if n>=3:
            # Chunk resampling: bounded temporary arrays even with large bootstrap runs.
            means=np.concatenate([a[rng.integers(0,n,size=(min(250,n_boot-i),n)),:].mean(axis=1)
                                  for i in range(0,n_boot,250)],axis=0)
            lo,hi=np.quantile(means,[.025,.975],axis=0)
        else:
            lo=hi=np.full(len(METRICS),np.nan)
        for k,m in enumerate(METRICS):
            summary.append(dict(group=group,metric=m,n_objects=n,estimate=float(a[:,k].mean()),
                sample_sd=float(a[:,k].std(ddof=1)) if n>1 else np.nan,
                ci95_low=float(lo[k]),ci95_high=float(hi[k])))
    return repeats,objects,pd.DataFrame(summary)

def fictional_demo(seed: int=2812) -> pd.DataFrame:
    """Deterministic, artificial geometric samples, not experimental or molecular data."""
    rng=np.random.default_rng(seed); rows=[]
    t=np.arange(128)*2*np.pi/128
    for group,axes in [("Fictional circle",(1,1,.04)),("Fictional ellipse",(1.32,.68,.07))]:
        for o in range(5):
            object_axes=np.array(axes)*rng.uniform(.96,1.04,3)
            for r in range(2):
                cloud=np.column_stack([np.cos(t),np.sin(t),np.sin(2*t+.2)])*object_axes
                cloud += rng.normal(0,.008,cloud.shape)
                # arbitrary rigid orientation: group comparisons use rotation-invariant descriptors
                q,_=np.linalg.qr(rng.normal(size=(3,3))); cloud=cloud@q+rng.normal(0,.2,3)
                for k, (x,y,z) in enumerate(cloud):
                    rows.append((group,f"{group.split()[-1]}{o+1}",f"R{r+1}",f"P{k+1}",x,y,z))
    return pd.DataFrame(rows,columns=REQUIRED)

def figure_summary(objects: pd.DataFrame, summary: pd.DataFrame, unit: str="a.u.", demo: bool=True):
    """Publication-oriented static summary with editable text and vector elements."""
    import matplotlib.pyplot as plt
    from matplotlib import rc_context
    labels={"rg":f"Radius of gyration ({unit})","axis_ratio_21":"Axis ratio 2:1",
            "axis_ratio_31":"Axis ratio 3:1","anisotropy":"Covariance anisotropy"}
    groups=sorted(objects.group.unique())
    colors=dict(zip(groups, [PALETTE[i%len(PALETTE)] for i in range(len(groups))]))
    with rc_context({"font.family":"DejaVu Sans","svg.fonttype":"none","axes.spines.top":False,
                     "axes.spines.right":False,"axes.labelcolor":"#213449","xtick.color":"#213449",
                     "ytick.color":"#213449","text.color":"#213449","font.size":11}):
        f,axs=plt.subplots(2,2,figsize=(11,7.3),constrained_layout=True)
        for i,(ax,m) in enumerate(zip(axs.flat,METRICS)):
            for j,g in enumerate(groups):
                obj=objects[objects.group==g][m].to_numpy()
                jitter=np.linspace(-.11,.11,len(obj)) if len(obj)>1 else [0]
                ax.scatter(j+np.asarray(jitter),obj,s=27,alpha=.72,color=colors[g],edgecolor="white",linewidth=.4,zorder=3)
                s=summary[(summary.group==g)&(summary.metric==m)].iloc[0]
                ax.scatter([j],[s.estimate],s=54,marker="D",fc="white",ec=colors[g],linewidth=1.6,zorder=5)
                if np.isfinite(s.ci95_low):
                    ax.vlines(j,s.ci95_low,s.ci95_high,color=colors[g],lw=2.2,zorder=4)
                    ax.hlines([s.ci95_low,s.ci95_high],j-.06,j+.06,color=colors[g],lw=1.3,zorder=4)
            ax.set_title(f"{chr(65+i)} | {labels[m]}", loc="left",fontweight="bold",pad=12)
            ax.set_xticks(range(len(groups)),groups,rotation=35 if len(groups)>3 else 15,ha="right")
            ax.grid(axis="y",color="#DCE5EC",alpha=.85,linewidth=.7)
            ax.set_axisbelow(True)
            if m!="rg": ax.set_ylim(-.03,1.03)
            else: ax.set_ylim(bottom=0)
        f.suptitle("FINGERPRINT 3D  /  GROUP GEOMETRY"+("  ·  FICTIONAL DEMO" if demo else "  ·  SUPPLIED OBSERVATIONS"),
                   fontsize=16,fontweight="bold",color="#102B43")
        f.supxlabel("Dots: independent object means  |  Diamonds: group means  |  Bars: object-bootstrap 95% intervals (n ≥ 3)",
                    fontsize=9)
    return f

def _clouds_json(data: pd.DataFrame):
    d=validate(data); clouds=[]
    groups=sorted(d.group.unique())
    # Cap interactive view explicitly; summary retains all observations.
    for i,(key,g) in enumerate(d.groupby(["group","object_id","repeat_id"],sort=True)):
        if i>=60: break
        a=g[["x","y","z"]].to_numpy(dtype=float)
        centered=a-a.mean(axis=0)
        n=len(a); ix=np.linspace(0,n-1,min(n,1500),dtype=int)
        # Preserve numeric stability and aspect ratios; display uses per-cloud fit.
        local_scale=float(np.max(np.abs(centered)))
        if local_scale <= 0: raise ValueError("Degenerate cloud")
        shown=(centered[ix]/local_scale).tolist()
        clouds.append({"group":key[0],"object":key[1],"repeat":key[2],"n":n,"shown":len(ix),
                       "points":shown,"unit_extent":local_scale,"color":PALETTE[groups.index(key[0])%len(PALETTE)]})
    return clouds, d.groupby(["object_id","repeat_id"]).ngroups

def interactive_html(data: pd.DataFrame, unit: str="a.u.", demo: bool=True) -> str:
    """Standalone 3D orbit viewer, no external scripts/network requests. Actual points only."""
    clouds,total=_clouds_json(data)
    if not unit or len(unit)>32 or not re.fullmatch(r"[A-Za-z0-9 ._/-]+",unit):
        raise ValueError("Unit must be a short plain-text label")
    payload=json.dumps({"clouds":clouds,"total":total,"unit":unit,"demo":bool(demo)},allow_nan=False).replace("<","\\u003c")
    html=r'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Fingerprint 3D · GenomicFlow</title><style>
*{box-sizing:border-box}body{margin:0;background:#091425;color:#edf4fa;font:15px system-ui,sans-serif}
article{max-width:1180px;margin:auto;padding:28px 20px}header{display:flex;align-items:end;justify-content:space-between;gap:12px;flex-wrap:wrap}
small{font-size:11px;letter-spacing:2px;color:#67dcdf}h1{font-size:clamp(28px,5vw,45px);margin:7px 0;font-weight:650;letter-spacing:-.04em}
p{color:#a7bacb;line-height:1.55}.badge{background:#203b4d;padding:8px 12px;border-radius:20px;font-size:12px;font-weight:600;color:#90f4e4}
main{display:grid;grid-template-columns:1fr 250px;gap:16px;margin-top:24px}.card{background:#0f2237;border:1px solid #26425b;border-radius:17px;overflow:hidden}
canvas{display:block;width:100%;height:min(68vh,620px);min-height:320px;touch-action:none;cursor:grab;background:radial-gradient(ellipse at center,#203d58,#0b192c 76%)}
canvas:active{cursor:grabbing}.controls{padding:18px}label{display:block;font-size:12px;color:#c5d4e4;margin-top:10px}
button,select{width:100%;background:#172d44;color:#e5f1f8;padding:10px;border:1px solid #365770;border-radius:9px;margin:6px 0;font:inherit}
button:hover,select:focus{border-color:#80e7e2}button{cursor:pointer}dl{font-size:13px;margin:20px 0}dt{color:#aac0d2}dd{margin:4px 0 15px;font-weight:650;font-size:17px}
footer{font-size:12px;color:#9eb4c9;margin-top:18px;line-height:1.6}a{color:#83d6e5}
@media(max-width:800px){main{grid-template-columns:1fr}canvas{height:56vh}.controls{display:grid;grid-template-columns:1fr 1fr;column-gap:12px}dl{grid-column:span 2}}
</style><article><header><div><small>GENOMICFLOW / OBSERVATIONAL GEOMETRY</small><h1>Fingerprint 3D</h1></div><div class="badge" id="badge"></div></header>
<p>Orbit supplied point coordinates. Coordinate centring and per-cloud display fit preserve shape ratios; scale differs between selections. No interpolation or inferred connections.</p>
<main><div class="card"><canvas id="canvas" aria-label="Interactive three-dimensional observed point cloud"></canvas></div><section class="card controls">
<div><label for="picker">Observed repeat</label><select id="picker"></select></div><div><label>Camera</label><button id="reset">Reset camera</button><button id="closer">Zoom in</button><button id="farther">Zoom out</button></div>
<dl><dt>Points shown / supplied</dt><dd id="count"></dd><dt>Display scale bar</dt><dd id="extent"></dd><dt>Interactive clouds</dt><dd id="coverage"></dd></dl>
</section></main>
<footer>Drag to rotate. Scroll or use the zoom buttons. Describes observed geometry only; no physical topology or biological identity is inferred. Repeated observations from one object are not independent. <a href="https://github.com/GenomicFlow">GenomicFlow</a>.</footer></article>
<script type="application/json" id="payload">PAYLOAD</script><script>
"use strict";
const d=JSON.parse(document.getElementById("payload").textContent), $=id=>document.getElementById(id);
$("badge").textContent=d.demo?"FICTIONAL GEOMETRY":"SUPPLIED OBSERVATIONS";
$("coverage").textContent=d.clouds.length+" / "+d.total;
for(let i=0;i<d.clouds.length;i++){const c=d.clouds[i],o=document.createElement("option");o.value=i;o.textContent=c.group+" · "+c.object+" · "+c.repeat;$("picker").append(o)}
const c=$("canvas"),ctx=c.getContext("2d");let az=.6,el=.45,zoom=1,drag=null;
const clamp=(x,a,b)=>Math.max(a,Math.min(x,b));
function draw(){const rect=c.getBoundingClientRect(),D=Math.min(devicePixelRatio||1,2),W=rect.width,H=rect.height;
 c.width=Math.floor(W*D);c.height=Math.floor(H*D);ctx.setTransform(D,0,0,D,0,0);ctx.clearRect(0,0,W,H);
 const v=d.clouds[+$("picker").value],scale=Math.min(W,H)*.27*zoom,co=Math.cos(az),si=Math.sin(az),ce=Math.cos(el),se=Math.sin(el);
 $("count").textContent=v.shown+" / "+v.n;$("extent").textContent=v.unit_extent.toPrecision(4)+" "+d.unit;
 function project(p){const [x,y,z]=p,X=x*co+z*si,Z=z*co-x*si;return [W/2+X*scale,H/2-(y*ce-Z*se)*scale,y*se+Z*ce]}
 function line(a,b,color,width=1){const A=project(a),B=project(b);ctx.strokeStyle=color;ctx.lineWidth=width;ctx.beginPath();ctx.moveTo(A[0],A[1]);ctx.lineTo(B[0],B[1]);ctx.stroke()}
 for(let i=-1;i<=1.001;i+=.25){line([i,-1.25,-1],[i,-1.25,1],"#32536865");line([-1,-1.25,i],[1,-1.25,i],"#32536865")}
 let p=v.points.map(project).sort((a,b)=>a[2]-b[2]);for(const x of p){const depth=clamp((x[2]+1.8)/3.6,.15,1);ctx.globalAlpha=.44+.53*depth;ctx.fillStyle=v.color;ctx.beginPath();ctx.arc(x[0],x[1],1.6+1.9*depth,0,Math.PI*2);ctx.fill()}ctx.globalAlpha=1;
 ctx.strokeStyle="#b4d7ec";ctx.lineWidth=2;let L=scale;ctx.beginPath();ctx.moveTo(20,H-30);ctx.lineTo(20+L,H-30);ctx.stroke();ctx.fillStyle="#c9dce8";ctx.font="12px system-ui";ctx.fillText(v.unit_extent.toPrecision(4)+" "+d.unit,20,H-40);
 ctx.fillStyle="#95b5ca";ctx.fillText("ORTHOGRAPHIC · POINTS ONLY",20,26)}
c.addEventListener("pointerdown",e=>{drag=[e.clientX,e.clientY];c.setPointerCapture(e.pointerId)});
c.addEventListener("pointermove",e=>{if(drag){az+=(e.clientX-drag[0])*.009;el=clamp(el+(e.clientY-drag[1])*.009,-1.5,1.5);drag=[e.clientX,e.clientY];draw()}});
function stop(){drag=null}c.addEventListener("pointerup",stop);c.addEventListener("pointercancel",stop);
c.addEventListener("wheel",e=>{e.preventDefault();zoom=clamp(zoom*Math.exp(-e.deltaY*.001),.35,3);draw()},{passive:false});
$("picker").onchange=draw;$("reset").onclick=()=>{az=.6;el=.45;zoom=1;draw()};
$("closer").onclick=()=>{zoom=clamp(zoom*1.25,.35,3);draw()};$("farther").onclick=()=>{zoom=clamp(zoom/1.25,.35,3);draw()};
new ResizeObserver(draw).observe(c);draw();</script></html>'''
    return html.replace("PAYLOAD",payload)

def plotly_view(data: pd.DataFrame, unit: str="a.u.",demo: bool=True):
    """Optional Plotly WebGL renderer, centred per repeat; requires plotly if installed."""
    import plotly.graph_objects as go
    clouds,total=_clouds_json(data)
    fig=go.Figure()
    for i,c in enumerate(clouds):
        p=np.array(c["points"])*c["unit_extent"]
        fig.add_trace(go.Scatter3d(x=p[:,0],y=p[:,1],z=p[:,2],mode="markers",
            marker=dict(size=3,color=c["color"],opacity=.9),name=c["object"]+" · "+c["repeat"],
            visible=(i==0), hovertemplate="x=%{x:.4g}<br>y=%{y:.4g}<br>z=%{z:.4g}<extra></extra>"))
    buttons=[dict(label=c["group"]+" · "+c["object"]+" · "+c["repeat"],method="update",
                args=[{"visible":[j==i for j in range(len(clouds))]}]) for i,c in enumerate(clouds)]
    fig.update_layout(title="Fingerprint 3D · "+("fictional geometry" if demo else "supplied observations"),
                      template="plotly_dark",height=650,margin=dict(l=0,r=0,b=10,t=110),
                      scene=dict(aspectmode="data",xaxis_title=f"x ({unit})",yaxis_title=f"y ({unit})",zaxis_title=f"z ({unit})"),
                      updatemenus=[dict(buttons=buttons,direction="down",x=.02,y=1.07)],
                      showlegend=False)
    fig.add_annotation(text=f"Centred repeat; up to 1,500 displayed points each; {len(clouds)}/{total} clouds shown",
                       xref="paper",yref="paper",x=0,y=-.04,showarrow=False,font=dict(size=11))
    return fig

def export_all(data, output_dir="fingerprint3d_output", unit="a.u.", demo=True, n_boot=2000, seed=20261229):
    p=Path(output_dir);p.mkdir(parents=True,exist_ok=True)
    rep,obj,summ=analyze(data,n_boot=n_boot,seed=seed)
    for name,frame in [("repeat_descriptors",rep),("object_descriptors",obj),("group_summary",summ)]:
        frame.to_csv(p/(name+".csv"),index=False)
    f=figure_summary(obj,summ,unit,demo)
    # Explicit fonttype during saving: renderer reads rcParams at save-time.
    import matplotlib as mpl
    with mpl.rc_context({"svg.fonttype":"none"}):
        f.savefig(p/"geometry_summary.svg",bbox_inches="tight",metadata={"Title":"Fingerprint 3D geometric summary","Creator":"GenomicFlow"})
    f.savefig(p/"geometry_summary.png",dpi=180,bbox_inches="tight")
    (p/"interactive_clouds.html").write_text(interactive_html(data,unit,demo),encoding="utf-8")
    (p/"run_metadata.json").write_text(json.dumps({"software":"GenomicFlow Fingerprint 3D","version":VERSION,
        "input_kind":"fictional geometry" if demo else "user-supplied observed coordinates","unit":unit,
        "bootstrap_replicates":n_boot,"bootstrap_seed":seed,"n_repeats":len(rep),"n_objects":len(obj),
        "dependencies":{"numpy":np.__version__,"pandas":pd.__version__,"matplotlib":mpl.__version__},
        "inference":"descriptive point-cloud geometry only; object bootstrap assumes independent objects",
        "software_reference":"https://github.com/GenomicFlow"},indent=2),encoding="utf-8")
    return rep,obj,summ,f
