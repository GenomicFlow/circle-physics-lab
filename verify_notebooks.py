"""Run each default notebook in a clean Python process and temporary directory."""
from pathlib import Path
import json, os, subprocess, sys, tempfile

ROOT=Path(__file__).resolve().parent
FILES=('CircleDynamics.ipynb','TopoTruth.ipynb','Fingerprint3D.ipynb')
RUNNER=r'''
from pathlib import Path
import json, sys
name=Path(sys.argv[1])
nb=json.loads(name.read_text(encoding='utf-8'))
if nb['nbformat'] != 4:
    raise ValueError(f'Unsupported notebook version in {name.name}')
cells=[c for c in nb['cells'] if c['cell_type']=='code']
globs=globals()
# In a non-notebook smoke test, verify interactive figure serialization rather than launching a browser.
try:
    import plotly.graph_objects as go
    import plotly.io as pio
    def _checked_figure_show(self,*args,**kwargs):
        data=pio.to_json(self,validate=True)
        if not data: raise RuntimeError('Empty Plotly output')
    go.Figure.show=_checked_figure_show
except ImportError:
    pass
for i,cell in enumerate(cells,1):
    exec(compile(''.join(cell['source']),f'{name.name} cell {i}','exec'),globs)
outputs=sorted(str(p.relative_to(Path.cwd())) for p in Path.cwd().rglob('*') if p.is_file() and '.mplconfig' not in p.parts)
print(f'PASS {name.name}: {len(cells)} code cells. Outputs: {outputs}')
'''
for name in FILES:
    with tempfile.TemporaryDirectory(prefix='circlelab-verify-') as workdir:
        env=dict(os.environ,MPLBACKEND='Agg',CIRCLEDYNAMICS_HEADLESS='1',MPLCONFIGDIR=str(Path(workdir)/'.mplconfig'))
        subprocess.run([sys.executable,'-c',RUNNER,str(ROOT/name)],cwd=workdir,env=env,check=True)
print('All default notebook code cells completed. Local Python smoke test only, not Colab service or scientific validation.')
