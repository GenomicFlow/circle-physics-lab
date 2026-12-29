import sys, pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
from matplotlib.colors import LinearSegmentedColormap
import circle_dynamics as cd
import fingerprint3d as f3
fig=plt.figure(figsize=(12.8,6.4),dpi=100,facecolor='#071321')
fig.text(.046,.91,'GENOMICFLOW / RESEARCH SOFTWARE',color='#58dce1', fontsize=13,fontweight='bold',family='DejaVu Sans')
fig.text(.043,.80,'CirclePhysics Lab',color='#f2f7ff',fontsize=41,fontweight='bold')
fig.text(.046,.735,'Measure shape. Compare evidence. Explore variation.',color='#aec4d6',fontsize=17)
fig.text(.046,.035,'FICTIONAL GEOMETRY DEMONSTRATIONS  •  v0.1.0 PROTOTYPE',color='#84a1b7',fontsize=10,fontweight='bold')
colors=['#64e2e8','#feb85b','#a89aff']; labels=['01  CIRCLE DYNAMICS','02  TOPOTRUTH','03  FINGERPRINT 3D']; subs=['Geometry over time','Supplied-label agreement','Observed point clouds']
for i in range(3):
 x=.045+i*.308
 box=FancyBboxPatch((x,.115),.294,.54,boxstyle='round,pad=0.008,rounding_size=0.02',transform=fig.transFigure,facecolor='#0e2133',edgecolor='#244156',linewidth=1.3,zorder=-1);fig.patches.append(box)
 fig.text(x+.016,.604,labels[i],color=colors[i],fontsize=12,fontweight='bold')
 fig.text(x+.016,.552,subs[i],color='#e4edf5',fontsize=13)
# Actual demo metrics from CircleDynamics: observed synthetic geometric radius by frame
obs=cd.load_observations(cd.synthetic_demo());m=cd.analyze(obs,draws=0)
a=fig.add_axes([.063,.18,.258,.31],facecolor='#0e2133');a.grid(color='#254054',alpha=.6,linewidth=.7);a.spines[['top','right']].set_visible(False);a.spines[['bottom','left']].set_color('#365067');a.tick_params(labelsize=8,colors='#8eaabd');a.plot(m.time,m.mean_radius,color=colors[0],linewidth=2,marker='o',ms=2.7);a.set_xlabel('Frame',color='#90aabd',fontsize=9);a.set_ylabel('Radius (a.u.)',color='#90aabd',fontsize=9)
# Existing fictional TopoTruth demonstration table, exact counts
count=np.array([[16,3,3,2],[3,17,2,2]]);b=fig.add_axes([.383,.215,.229,.24],facecolor='#0e2133');cm=LinearSegmentedColormap.from_list('mat',['#142a3b','#f2ad50']);b.imshow(count,cmap=cm,vmin=0,vmax=17,aspect='auto');b.set_xticks(range(4),['Closed','Open','Abstain','Missing'],fontsize=7.6,color='#b5c8d6');b.set_yticks(range(2),['Closed','Open'],fontsize=8,color='#b5c8d6');b.tick_params(length=0);[s.set_visible(False) for s in b.spines.values()]
for j in range(2):
 for k in range(4):b.text(k,j,str(count[j,k]),ha='center',va='center',color='#071321' if count[j,k]>10 else '#f7e9ca',fontsize=15,fontweight='bold')
# Same fictional point clouds, shown with an orthographic perspective using a common camera.
D=f3.fictional_demo();c=fig.add_axes([.686,.19,.246,.30],facecolor='#0e2133');c.set_axis_off()
# Orthogonal projection: one common camera direction for both examples.
az,el=np.deg2rad(28),np.deg2rad(22)
right=np.array([-np.sin(az),np.cos(az),0]);up=np.array([-np.cos(az)*np.sin(el),-np.sin(az)*np.sin(el),np.cos(el)]);view=np.cross(right,up)
for i,(group,g) in enumerate(D.groupby('group',sort=True)):
 g=g[(g.object_id==g.object_id.iloc[0]) & (g.repeat_id==g.repeat_id.iloc[0])];P=g[['x','y','z']].to_numpy();P=P-P.mean(axis=0)
 X=P@right+(i-.5)*2.12;Y=P@up;Z=P@view;idx=np.argsort(Z);c.scatter(X[idx],Y[idx],s=22,c=[colors[0] if i==0 else colors[2]],edgecolors='none',alpha=.9)
c.set_aspect('equal');c.set_xlim(-2.6,2.6);c.set_ylim(-1.25,1.25);c.text(0,-1.12,'Two fictional point clouds',color='#90aabd',fontsize=8,ha='center')
fig.savefig(pathlib.Path(__file__).with_name('social-preview.png'),dpi=100,facecolor=fig.get_facecolor())
