import pandas as pd, pathlib, html
R=pathlib.Path('/home/user/detectingsalinityrs'); SV=R/'runs/v1/sensitivity'; G=pathlib.Path(__file__).parent/'gen'
e=html.escape
s3=open(pathlib.Path(__file__).parent/'s3.html').read()
st=pd.read_csv(SV/'table3_stability.csv'); st=st[st.config=='channel_10km']
b=pd.read_csv(R/'runs/v1/stats/manuscript/table_basins.csv',dtype=str); hl=dict(zip(b['Hypothesis'].str.split(':').str[0], b['Hypothesis']))
REG=['Suwannee','Big Bend','SE Louisiana','Neches']
p=st.pivot(index='hypothesis',columns='region',values='seeds_supported')
s4='<div class="scroll"><table><caption>Table S4. Table 3 stability: seeds (of 3) in which each regional test is supported, distance rule</caption><thead><tr><th>Hypothesis</th>'+''.join(f'<th>{r}</th>' for r in REG)+'</tr></thead><tbody>'+''.join(
 f'<tr><td>{e(hl[h])}</td>'+''.join(f'<td>{int(p.loc[h,r])} / 3</td>' for r in REG)+'</tr>' for h in p.index)+'</tbody></table></div>'
sec=f'''<section id="sensitivity">
<h2>Sensitivity: a distinct, less green growing season near salt holds across seeds and exposure definitions</h2>
<p>Each analysis was rerun with three pixel-sample seeds and ten exposure definitions: the 10 km distance rule, and swamp within 1, 5 or 10 km of coastal swamp loss (C-CAP 1996 forested wetland that is another class in 2021, within 20 km of the salt-water edge), counting all loss, natural loss only or anthropogenic loss only. Anthropogenic loss is loss to developed land, cultivated land or pasture/hay; natural loss is everything else, mostly scrub-shrub and marsh. Controls are always swamp at least 25 km up the channel from the salt-water edge, at least 5 km from it in a straight line, and, in the loss zones, farther from any coastal loss than both 2 km and the buffer.</p>
<p>Exposed EVI differs in distribution from the control (H1B) in 85–94% of units under every definition. Lower growing-season EVI (H3A) holds in 71% of units under the distance rule and 77–87% in the 5 and 10 km loss zones, and lower median EVI (H1A) rises from 53% to 77–83% there. Falling exposed EVI (H2A) holds in 56–74%. The loss zones test fewer units, though: controls must lie beyond the buffer from any loss, which leaves 15–16 units at 1 km, 11–12 at 5 km and 10 at 10 km, against 22 under the distance rule. The widening-gap (H2B) and dormant-season (H3B) hypotheses fade as the buffer grows (H3B 0% at 10 km). Seeds move unit-level support by up to 15 points.</p>
<p>At 1 km, where the two zones are distinct, swamp near natural loss shows lower median and growing-season EVI more often than swamp near anthropogenic loss (H1A 64% against 50%, H3A 60% against 43%); falling EVI (H2A) is about the same (56% and 59%). At 5 and 10 km the zones largely overlap. In Table 3, the Suwannee and Big Bend calls are the same in all three seeds except Suwannee H3C and H3D (1 of 3). SE Louisiana H1B (1 of 3) and H2B (2 of 3) and Neches H2A (1 of 3) are seed-sensitive. Bayou Cutler has no loss-zone controls at 5 km and beyond, because all its upstream swamp is within 5 km of coastal loss. Within-region well calibration is ρ = −0.50 (median EVI) and −0.65 (growing season) under the distance rule, and −0.56 to −0.61 and −0.68 to −0.70 under the loss zones.</p>
{s3}
<p class="note">Seeds: step 03 pixel draw 0, 1 and 2 (steps 04–05 test thinning 1, 2, 3). Bold: ≥ 75% of units. Units tested: units with ≥ 10 exposed and ≥ 10 control pixels in the run. Pixel counts are pixel-epochs in each class. Full grid, including natural and anthropogenic zones at 5 and 10 km: runs/v1/sensitivity/summary.md (docs/results_page/tables/sensitivity_*.csv).</p>
{s4}
</section>'''
(G/'sensitivity.html').write_text(sec)
