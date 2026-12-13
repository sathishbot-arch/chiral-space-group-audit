"""Cluster-deduplicated space-group shares from the cached beta-rich table (205,624 entries, 30% sequence clusters)."""
import pandas as pd, gemmi, json
d=pd.read_csv('ss2_table_full.csv',usecols=['id','sg','res','c30'])
rep=d.sort_values('res').groupby('c30').head(1)   # best-resolution entry per 30% cluster
def k(s):
    g=gemmi.find_spacegroup_by_name(s)
    return 'unparsed' if g is None else ('centro' if g.is_centrosymmetric() else ('sohncke' if g.is_sohncke() else 'noncentro_nonsohncke'))
out={}
for name,x in [('all_entries',d),('one_per_c30',rep)]:
    vc=x.sg.value_counts(); n=len(x)
    out[name]=dict(n=n,top6={s:[int(v),round(100*v/n,2)] for s,v in vc.head(6).items()},classes=x.sg.map(k).value_counts().to_dict())
print(json.dumps(out,indent=1)); json.dump(out,open('chiral_pdb_dedup.json','w'),indent=1)
