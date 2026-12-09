import numpy as np, pandas as pd, geopandas as gpd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
S='runs/v1/qc04'
d=pd.read_parquet(f'{S}/d.parquet')
e=pd.read_parquet('data/salt_edge/edge240.parquet')
coast=gpd.read_file('data/coastline_gulf_atlantic.gpkg').to_crs(5070)
xmin,xmax=d.x.min()-30e3,d.x.max()+30e3; ymin,ymax=d.y.min()-30e3,d.y.max()+30e3
coast=coast.cx[xmin:xmax,ymin:ymax]
ee=e[(e.x>xmin)&(e.x<xmax)&(e.y>ymin)&(e.y<ymax)]
fl=d[d.flag]
bins=[(2,10,'#f2b134','outlet 2–10 km from edge'),(10,25,'#e07b39','10–25 km'),(25,1e9,'#8c2d04','>25 km (inland sink / closed network)')]
bad=d[(d.grp=='control')&(d.euc_km<=2)]
def panel(ax,box,ms_all=1,ms_e=.3,edge_step=1,title=None):
    x0,x1,y0,y1=box
    sub=ee[(ee.x>x0)&(ee.x<x1)&(ee.y>y0)&(ee.y<y1)].iloc[::edge_step]
    ax.scatter(sub.x,sub.y,s=ms_e,c='#9ecae1',lw=0,rasterized=True)
    coast.plot(ax=ax,color='#555',lw=.4)
    a=d[(d.x>x0)&(d.x<x1)&(d.y>y0)&(d.y<y1)]
    ax.scatter(a.x,a.y,s=ms_all,c='#cfcfcf',lw=0,rasterized=True)
    for lo,hi,col,_ in bins:
        b=fl[(fl.outlet_salt_km>lo)&(fl.outlet_salt_km<=hi)]
        ax.scatter(b.x,b.y,s=ms_all*3,c=col,lw=0,rasterized=True)
    ax.scatter(bad.x,bad.y,s=ms_all*14,facecolors='none',edgecolors='#d62728',lw=.6)
    ax.set_xlim(x0,x1); ax.set_ylim(y0,y1); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(''); ax.set_ylabel('')
    L=20e3 if x1-x0<300e3 else 100e3; ax.plot([x1-(x1-x0)*.04-L,x1-(x1-x0)*.04],[y0+(y1-y0)*.05]*2,'k',lw=2); ax.text(x1-(x1-x0)*.04-L/2,y0+(y1-y0)*.07,f'{L/1e3:.0f} km',ha='center',fontsize=7)
    if title: ax.set_title(title,fontsize=9,loc='left')
fig=plt.figure(figsize=(14,7.6))
ax0=fig.add_axes([.01,.44,.98,.53])
panel(ax0,(xmin,xmax,ymin,ymax),ms_all=1.5,ms_e=.4,edge_step=3,title='Sampled PFO pixels and QC flags, seed 0, channel 10 km (salt-water edge = C-CAP 1996 estuarine + coastline)')
boxes={'A  Atchafalaya–Barataria: Bayou Cutler and Mississippi controls':(515e3,635e3,705e3,780e3),
       'B  Neches / Sabine Lake (+35 km override)':(110e3,230e3,735e3,845e3),
       'C  West-central Florida karst (inland termini)':(1235e3,1300e3,785e3,850e3)}
for i,(k,b) in enumerate(boxes.items()):
    ax0.add_patch(plt.Rectangle((b[0],b[2]),b[1]-b[0],b[3]-b[2],fill=False,ec='k',lw=.8)); ax0.text(b[0],b[3]+4e3,k[0],fontsize=10,weight='bold')
    ax=fig.add_axes([.01+i*.333,.01,.32,.38]); panel(ax,b,ms_all=4,ms_e=2,title=k)
h=[Line2D([],[],marker='o',ls='',color='#9ecae1',label='salt-water edge cell (240 m)'),
   Line2D([],[],marker='o',ls='',color='#cfcfcf',label='sampled pixel, channel path reaches edge')]+\
  [Line2D([],[],marker='o',ls='',color=c,label='QC review: '+l) for *_,c,l in bins]+\
  [Line2D([],[],marker='o',ls='',mfc='none',mec='#d62728',label='control pixel ≤ 2 km straight-line from edge')]
ax0.legend(handles=h,loc='lower left',fontsize=8,frameon=True)
fig.savefig('docs/figures/qc04_review_map.png',dpi=170)
