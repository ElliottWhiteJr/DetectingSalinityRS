import json, numpy as np, pandas as pd, geopandas as gpd, shapely
S='runs/v1/qc04'
R='runs/v1/sensitivity/s0/channel_10km'
s=pd.read_parquet('runs/v1/cfs_samples.parquet', columns=['tile_id','x','y','river_id','terminal_id','river_name','channel_km','snap_m','outlet_salt_km','channel_ref','dist_salt_m','huc8','flowline_id'])
pg=pd.read_csv(f'{R}/pixel_groups.csv.gz', usecols=['x','y','basin1','group','dmet']).drop_duplicates(['x','y'])
d=s.merge(pg,on=['x','y'],how='left')
d['flag']=d.outlet_salt_km>2
d['euc_km']=d.dist_salt_m/1000
d['grp']=d.group.fillna('dropped')
d['hu4']=d.huc8.str[:4]
print('flagged pixels by group:'); print(pd.crosstab(d.flag,d.grp,margins=True))
print('\nflagged px by hu4 x group'); print(pd.crosstab(d[d.flag].hu4,d[d.flag].grp,margins=True))
# mismatch: controls close to salt edge in straight line
c=d[d.grp=='control']
for lim in [2,5,10]:
    m=c.euc_km<=lim
    print(f'controls within {lim} km straight-line of salt edge: {m.sum()} of {len(c)} ({100*m.mean():.1f}%), flagged among them {c[m].flag.sum()}')
e=d[d.grp=='exposed']
print('exposed with straight-line >25 km:', (e.euc_km>25).sum(), 'of', len(e))
# ratio channel/straight
d['ratio']=d.dmet/d.euc_km.clip(lower=0.5)
print('\ncontrols within 5 km straight-line by unit:')
cc=c[c.euc_km<=5].groupby(['basin1','river_name'],dropna=False).agg(n=('x','size'),med_dmet=('dmet','median'),med_euc=('euc_km','median'),flag=('flag','sum'),hu4=('hu4','first')).sort_values('n',ascending=False)
print(cc.head(20).round(1).to_string())
d.to_parquet(f'{S}/d.parquet')
