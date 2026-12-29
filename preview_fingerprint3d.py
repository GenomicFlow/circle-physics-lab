"""Generate the accompanying fictional demonstration graphic; no biological inference."""
from pathlib import Path
import matplotlib.pyplot as plt
from fingerprint3d import fictional_demo

d=fictional_demo()
fig=plt.figure(figsize=(11,6),facecolor='#091425')
fig.text(.055,.91,'FINGERPRINT 3D',color='#ecf4fa',fontsize=27,fontweight='bold')
fig.text(.057,.855,'POINT-CLOUD GEOMETRY  /  FICTIONAL DEMO',color='#6bd8db',fontsize=12,fontweight='bold')
for i,(group,name,color) in enumerate([('Fictional circle','circle1','#22c6cc'),('Fictional ellipse','ellipse1','#f5b640')]):
    ax=fig.add_axes([.055+i*.465,.13,.43,.65],projection='3d',facecolor='#102238')
    g=d[(d.object_id==name)&(d.repeat_id=='R1')]
    a=g[['x','y','z']].to_numpy();b=a-a.mean(0)
    ax.scatter(*b.T,c=color,s=15,alpha=.96,depthshade=True,edgecolors='none')
    ax.set_box_aspect((1,1,1));ax.view_init(elev=18,azim=-13)
    for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
        axis.set_pane_color((.08,.14,.23,.55));axis._axinfo['grid']['color']=(.24,.34,.45,.6)
        axis.line.set_color('#6d879e');axis.label.set_color('#ccdee9')
    ax.set_xticks([-1.5,0,1.5]);ax.set_yticks([-1.5,0,1.5]);ax.set_zticks([-1.5,0,1.5]);ax.tick_params(colors='#a4b8c9',labelsize=8);ax.set_xlabel('x');ax.set_ylabel('y');ax.set_zlabel('z')
    ax.set_xlim(-1.5,1.5);ax.set_ylim(-1.5,1.5);ax.set_zlim(-1.5,1.5);ax.set_title(group,color='#dfeef7',pad=12,fontsize=15)
fig.text(.055,.055,'Equal coordinate scales and view  ·  128 points per example  ·  no inferred connectivity or topology',color='#a8bfd3',fontsize=11)
p=Path('fingerprint3d_output');p.mkdir(exist_ok=True)
fig.savefig(p/'geometry_3d_preview.png',dpi=180,facecolor=fig.get_facecolor())
