import pandas as pd, json
from scipy.stats import mannwhitneyu
T=pd.read_csv('cod_biomineral_entries_labelled.csv'); T=T[T.origin!='theoretical']
T['cls']=T.apply(lambda r:'centro' if r.centro else ('sohncke' if r.sohncke else 'noncentro_nonsohncke'),axis=1)
tab=T.groupby(['origin','cls']).size().unstack(fill_value=0); print(tab)
ph=T.groupby('origin').phase.nunique(); print(ph)
# phases where >1 space group reported among non-theoretical entries
multi={p:sorted(set(g.sgnum.dropna().astype(int))) for p,g in T.groupby('phase') if g.sgnum.nunique()>1}; print('multi',multi)
odd=T[(T.cls!='centro')&(~T.phase.isin(['Monohydrocalcite','Struvite','Whitlockite','Ferrihydrite','Vaterite']))][['phase','cod','sg','origin','title']]
print(odd.to_string())
h=T[T.phase=='Hydroxylapatite']; same=h[h.title.str.contains('human dental enamel')]
e=same[same.origin=='biogenic']; s=same[same.origin=='synthetic']
res={}
for p in ['a','c']:
    u=mannwhitneyu(e[p],s[p],alternative='two-sided')
    res[p]=dict(enamel_median=float(e[p].median()),enamel_range=[float(e[p].min()),float(e[p].max())],n_enamel=len(e),
        synthetic_median=float(s[p].median()),synthetic_range=[float(s[p].min()),float(s[p].max())],n_synth=len(s),U=float(u.statistic),p=float(u.pvalue),
        cliffs_delta=float((sum((x>y)-(x<y) for x in e[p] for y in s[p]))/(len(e)*len(s))))
print(json.dumps(res,indent=1)); print(same.doi.unique())
json.dump(dict(table=tab.to_dict(),phases_by_origin=ph.to_dict(),multi_sg=multi,hap_cells=res),open('cod_summary.json','w'),indent=1)
