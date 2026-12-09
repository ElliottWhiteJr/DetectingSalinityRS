import re, html, pandas as pd, pathlib
R=pathlib.Path('/home/user/detectingsalinityrs'); M=R/'runs/v1/stats/manuscript'; G=pathlib.Path(__file__).parent/'gen'; SV=R/'runs/v1/sensitivity'
e=html.escape
def yn(v): return '<span class="yes">Yes</span>' if v=='True' else '<span class="no">No</span>'
def sup(v): v=str(v).strip(); return f'<strong>{e(v)}</strong>' if v.endswith('*') else e(v)
REG=['Suwannee','Big Bend','SE Louisiana','Neches']
t=pd.read_csv(M/'table3_regions.csv',dtype=str)
rows=[]
for _,r in t.iterrows():
    if r['Hypothesis'].startswith('H'):
        rows.append('<tr><td>'+e(r['Hypothesis'])+'</td>'+''.join(f'<td>{yn(r[c])}</td>' for c in REG)+f'<td>{sup(r["Support (%)"])}</td></tr>')
    else:
        rows.append('<tr><td>'+e(r['Hypothesis'])+'</td>'+''.join(f'<td>{e(str(r[c]))}</td>' for c in REG)+f'<td>{e(str(r["Support (%)"]))}</td></tr>')
t3='<div class="scroll"><table><caption>Table 3. Hypothesis tests by region, epoch 2016–2025 (changes 1986–95 → 2016–25)</caption><thead><tr><th>Hypothesis</th>'+''.join(f'<th>{c}</th>' for c in REG)+'<th>Support (%)</th></tr></thead><tbody>'+''.join(rows)+'</tbody></table></div>'
b=pd.read_csv(M/'table_basins.csv',dtype=str)
s1='<div class="scroll"><table><caption>Table S1. Hypothesis support across river and HUC6 control units with ≥ 10 control and ≥ 10 exposed pixels (21 units, 125 tiles)</caption><thead><tr><th>Hypothesis</th><th>Units tested</th><th>Supported</th><th>Support (%)</th></tr></thead><tbody>'+''.join(
  f'<tr><td>{e(r["Hypothesis"])}</td><td>{r["Units tested"]}</td><td>{r["Supported"].strip()}</td><td>{sup(r["Support (%)"])}</td></tr>' for _,r in b.iterrows())+'</tbody></table></div>'
hyp=f'''<section id="hypotheses">
<h2>With the salt-water edge fixed, all four regions can be tested; growing-season EVI is lower near salt in three of them</h2>
<p>The regional tests compare exposed (downstream) swamp with the control (upstream) swamp of the same river, as in the 2021 paper. Channel distance is now measured to the salt-water edge (C-CAP 1996 estuarine habitat or the coastline) rather than to the open coastline, which put the Louisiana (Bayou Cutler, Barataria) and Neches wells within reach of exposed swamp for the first time. Three hypotheses hold in three of the four regions: the exposed EVI distribution differs from the control (H1B), exposed swamp has lower growing-season EVI (H3A), and a lower growing-season to dormant-season ratio (H3C).</p>
<p>The regions differ in how. On the Suwannee and the Neches, exposed swamp is less green than its control (median −0.030 and −0.047; growing season −0.062 and −0.037). On the Suwannee and in Big Bend, exposed EVI is trending down (H2A); in Big Bend its median also fell between the first and last epochs (−0.015, H2C), although it is not lower than the control's. In SE Louisiana exposed and control swamp have about the same median, but the exposed swamp has a much flatter season (GS:DS −0.22, H3C) with higher dormant-season EVI (H3B). The gap between exposed and control widened in SE Louisiana and the Neches (H2B), the two regions not tested before.</p>
{t3}
<p class="note">Yes / No: supported at α = 0.05 (one-sided Wilcoxon, or KS for H1B). Bold: supported in ≥ 75% of columns. Pixel counts (control / exposed): Suwannee 1,287 / 401, Big Bend 1,648 / 577, SE Louisiana 784 / 2,633, Neches 1,605 / 1,042. The Neches salt limit is moved 35 km upstream (config/river_overrides.csv), because its wells with 2–4 ppt porewater lie 30–34 channel-km above the C-CAP salt-water edge.</p>
<figure><img src="fig4_regional_kde.png" alt="Four density plots of median EVI, upstream in blue and downstream in red, for Suwannee, Big Bend, SE Louisiana and Neches.">
<figcaption>Figure 4. Median EVI (2016–25) of control (upstream, blue) and exposed (downstream, red) swamp by region, with medians (dashed) and median ± MAD.</figcaption></figure>
<figure><img src="fig5_epoch_series.png" alt="Four panels of epoch medians with interquartile bars from 1990 to 2020 for upstream and downstream swamp by region.">
<figcaption>Figure 5. Epoch medians (bars: interquartile range) of median EVI by region. Δmedian is the change from the first to the last epoch, with its Wilcoxon p-value.</figcaption></figure>
<div class="pair">
<figure><img src="fig6_pooled.png" alt="Pooled epoch series, average-year curves and EVI distributions for upstream and downstream swamp.">
<figcaption>Figure 6. All regions pooled. A) Epoch series: exposed swamp fell by 0.007 (p = 0.044); control swamp did not change (+0.001, p = 0.51). B) Average year: exposed swamp is slightly less green than control in every month, most in the growing season. C) Distributions (n = 5,324 control / 4,653 exposed; medians 0.43 and 0.41).</figcaption></figure>
<figure><img src="fig7_region_kde.png" alt="Two density plots comparing regions, upstream and downstream.">
<figcaption>Figure 7. Median-EVI distributions by region for A) control and B) exposed swamp, with the pooled distribution in black.</figcaption></figure>
</div>
<h3>Across control units</h3>
<p>21 river and HUC6 control units have at least 10 exposed and 10 control pixels. H1B holds in 86% of units, H3A (lower growing-season EVI) in 71%, and H2A (falling exposed EVI) and H3C (lower seasonal ratio) in 67%. H1A, lower exposed median EVI, holds in 48%. The change hypotheses (H2B, H2C, H3D) and the dormant-season hypothesis (H3B) hold in 24–38%.</p>
{s1}
<p class="note">Sampling note: each tile's pixels are drawn with a fixed per-tile seed (since 9 Dec 2026), so adding tiles no longer changes the pixels drawn in existing tiles. Calls near p = 0.05 are sensitive to the pixel draw; see the seed results in the sensitivity section.</p>
</section>'''
(G/'hypotheses.html').write_text(hyp)

bd='''<section id="basin-drivers">
<h2>Basin drivers: with 22 units, no environmental driver stands out</h2>
<p>22 control units have both exposed and control pixels in 2016–25. The basin-driver analysis (stats/07_basin_drivers.R) relates three unit-level responses (hypothesis support, and the exposed swamp's median-EVI and GS:DS departures from control) to 12 environmental predictors each: rainfall, drought and storm trends, discharge, gage-height, conductance and groundwater trends, drainage density, the share of anthropogenic channels, elevation and channel distance. Each test uses a spatial model (GLS with an exponential correlation and nugget) when the residuals are spatially correlated.</p>
<p>None of the 36 tests has p &lt; 0.05. Before the salt-water-edge fix, four did, about twice the number expected by chance; those associations did not survive the corrected distances and controls. The conductance trend, the most direct salinity proxy, is available for only 9 units. The driver question needs the larger, randomly sampled set of rivers in the workflow spec (docs/WORKFLOW_SPEC.md).</p>
<p class="note">Coast-wide, 7,674 km² of the 64,869 km² of 1996 forested wetland changed class by 2021: 6,507 km² to natural classes (5,740 km² scrub-shrub or marsh, 606 km² upland forest, grassland or bare land, 161 km² water or shore) and 1,167 km² to anthropogenic classes (1,009 km² developed, 158 km² cultivated or pasture/hay). The loss-zone results are in the sensitivity section below.</p>
</section>'''
(G/'basin.html').write_text(bd)

ss=pd.read_csv(SV/'support_summary.csv') if (SV/'support_summary.csv').exists() else None
L=pd.read_csv(SV/'support_long.csv')
agg=L.groupby(['config','hypothesis']).pct_supported.agg(['mean','min','max']).round(0).astype(int)
nb=L.groupby('config').n_basins.agg(['min','max'])
gr=pd.read_csv(SV/'groups.csv').groupby('config')[['exposed','control']].mean().round(0).astype(int)
CF=[('channel_10km','Distance ≤ 10 km'),('zone_all_1km','Loss zone 1 km'),('zone_all_5km','Loss zone 5 km'),('zone_all_10km','Loss zone 10 km'),('zone_natural_1km','Natural loss 1 km'),('zone_anthropogenic_1km','Anthropogenic loss 1 km')]
hl=dict(zip(b['Hypothesis'].str.split(':').str[0], b['Hypothesis']))
rows=[]
for h in ['H1A','H1B','H2A','H2B','H2C','H3A','H3B','H3C','H3D']:
    c=[]
    for k,_ in CF:
        m,lo,hi=agg.loc[(k,h)]; s=f'{m} ({lo}–{hi})' if lo!=hi else f'{m}'
        c.append(f'<td><strong>{s}</strong></td>' if m>=75 else f'<td>{s}</td>')
    rows.append(f'<tr><td>{e(hl[h])}</td>'+''.join(c)+'</tr>')
rows.append('<tr><td>Units tested</td>'+''.join(f'<td>{nb.loc[k,"min"]}' + (f'–{nb.loc[k,"max"]}' if nb.loc[k,"min"]!=nb.loc[k,"max"] else '')+'</td>' for k,_ in CF)+'</tr>')
rows.append('<tr><td>Exposed / control pixels (all epochs, mean)</td>'+''.join(f'<td>{gr.loc[k,"exposed"]:,} / {gr.loc[k,"control"]:,}</td>' for k,_ in CF)+'</tr>')
s3='<div class="scroll"><table><caption>Table S3. Hypothesis support (% of units) across three pixel-sample seeds: mean (range), by exposure definition</caption><thead><tr><th>Hypothesis</th>'+''.join(f'<th>{n}</th>' for _,n in CF)+'</tr></thead><tbody>'+''.join(rows)+'</tbody></table></div>'
st=pd.read_csv(SV/'table3_stability.csv'); print(st.head(3)); print(st.columns.tolist())
open('/tmp/claude-0/s/749992850439/scratchpad/site/s3.html','w').write(s3)
