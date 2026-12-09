import re, html, pandas as pd, pathlib
R=pathlib.Path('/home/user/detectingsalinityrs'); M=R/'runs/v1/stats/manuscript'; G=pathlib.Path(__file__).parent/'gen'
e=html.escape
def yn(v): return '<span class="yes">Yes</span>' if v=='True' else '<span class="no">No</span>'
def sup(v): v=str(v); return f'<strong>{e(v)}</strong>' if v.endswith('*') else e(v)
# Table 3 (Florida columns)
t=pd.read_csv(M/'table3_regions.csv',dtype=str)
rows=[]
for _,r in t.iterrows():
    h=r['Hypothesis']
    if h.startswith('H'):
        s=sorted([r['Suwannee'],r['Big Bend']]).count('True')*50
        rows.append(f'<tr><td>{e(h)}</td><td>{yn(r["Suwannee"])}</td><td>{yn(r["Big Bend"])}</td><td>{sup(str(s)+("*" if s>=75 else ""))}</td></tr>')
    else:
        rows.append(f'<tr><td>{e(h)}</td><td>{e(r["Suwannee"])}</td><td>{e(r["Big Bend"])}</td><td>{e(r["Support (%)"])}</td></tr>')
t3='<div class="scroll"><table><caption>Table 3. Hypothesis tests by region, epoch 2016–2025 (changes 1986–95 → 2016–25)</caption><thead><tr><th>Hypothesis</th><th>Suwannee</th><th>Big Bend</th><th>Support (%)</th></tr></thead><tbody>'+''.join(rows)+'</tbody></table></div>'
b=pd.read_csv(M/'table_basins.csv',dtype=str)
s1='<div class="scroll"><table><caption>Table S1. Hypothesis support across river and HUC6 control units with ≥ 10 control and ≥ 10 exposed pixels (21 units, 125 tiles)</caption><thead><tr><th>Hypothesis</th><th>Units tested</th><th>Supported</th><th>Support (%)</th></tr></thead><tbody>'+''.join(
  f'<tr><td>{e(r["Hypothesis"])}</td><td>{r["Units tested"]}</td><td>{r["Supported"].strip()}</td><td>{sup(r["Support (%)"])}</td></tr>' for _,r in b.iterrows())+'</tbody></table></div>'
h=(G/'hypotheses.html').read_text()
tabs=re.findall(r'<div class="scroll"><table>.*?</table></div>',h,flags=re.S); assert len(tabs)==2
h=h.replace(tabs[0],t3).replace(tabs[1],s1)
paras=re.findall(r'<p>.*?</p>',h,flags=re.S)
h=h.replace(paras[0],'<p>The regional tests compare exposed (downstream) swamp with the control (upstream) swamp of the same river, as in the 2021 paper. Three hypotheses hold in both Florida regions: the exposed EVI distribution differs from the control (H1B), exposed EVI is trending down (H2A), and exposed swamp has lower growing-season EVI (H3A). On the Suwannee, exposed swamp is less green than its control (median −0.034, growing season −0.070) and its seasonal ratio has fallen further than the control\'s (H3D), but its median has not changed between the first and last epochs. In Big Bend, exposed and control swamp have about the same median EVI, yet the exposed swamp is the one changing: its median fell by 0.018 between epochs (H2C), and its growing-season to dormant-season ratio is lower (H3C, −0.26).</p>')
h=h.replace(paras[1] if 'Splitting' in paras[1] else [p for p in paras if 'Splitting' in p][0],
 '<p>With the 55 Louisiana and Texas tiles in, 21 river and HUC6 control units have at least 10 exposed and 10 control pixels, up from 4. Twelve of them are the new Louisiana and Texas rivers, chosen for their swamp near the coast rather than for wells. H1B holds in 86% of units, and H2A (falling exposed EVI) and H3A (lower growing-season EVI) in 71%. H1A, lower exposed median EVI, holds in 62%. The change hypotheses (H2B, H2C, H3D) and the dormant-season hypothesis (H3B) hold in fewer than a third.</p>')
h=re.sub(r'Pixel counts \(control / exposed\): Suwannee [0-9,]+ / [0-9]+, Big Bend [0-9,]+ / [0-9]+','Pixel counts (control / exposed): Suwannee 1,287 / 138, Big Bend 1,648 / 331',h)
h=h.replace('<h2>Florida reproduces the 2021 pattern; Louisiana and the Neches have no exposed swamp to test</h2>','<h2>Florida reproduces most of the 2021 pattern, and the new Louisiana and Texas rivers mostly agree</h2>')
h=re.sub(r'exposed swamp fell by 0\.012 \(p = 2e−7\); control swamp did not change \(−0\.003, p = 0\.34\)','exposed swamp fell by 0.010 (p = 2e−7); control swamp did not change (−0.001, p = 0.23)',h)
h=h.replace('n = 5,993 control / 499 exposed','n = 6,016 control / 469 exposed')
h+='\n<p class="note">Sampling note: until 9 Dec 2026, step 03 drew all tiles\' pixels from one random stream, so adding tiles changed which pixels were drawn in existing tiles. Each tile now has its own fixed seed. The redraw flipped one call, Suwannee H3C (p went from below 0.05 to 0.13), so results near p = 0.05 should be read as sensitive to the pixel draw.</p>' if 'Sampling note' not in h else ''
(G/'hypotheses.html').write_text(h)
