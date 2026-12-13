"""Label COD entries of biomineral phases as biogenic / synthetic / geogenic-or-unspecified (keyword rules + manual check)."""
import pandas as pd, re, glob, gemmi, json
PH={'Calcite':['calcite','magnesian calcite','calcite magnesian'],'Aragonite':['aragonite'],'Vaterite':['vaterite'],
'Monohydrocalcite':['monohydrocalcite'],'Hydroxylapatite':['hydroxylapatite','hydroxylapatite-dental','carbonate-hydroxylapatite','hydroxyapatite'],
'Fluorapatite':['fluorapatite'],'Brushite':['brushite'],'Whitlockite':['whitlockite'],'Struvite':['struvite'],'Whewellite':['whewellite'],
'Weddellite':['weddellite'],'Magnetite':['magnetite'],'Greigite':['greigite'],'Pyrite':['pyrite'],'Goethite':['goethite'],
'Ferrihydrite':['ferrihydrite'],'Celestine':['celestine','celestite'],'Baryte':['baryte','barite'],'Gypsum':['gypsum'],'Fluorite':['fluorite']}
FILES={'Hydroxylapatite':['Hydroxylapatite.csv','Hydroxyapatite.csv'],'Baryte':['Baryte.csv','Barite.csv']}
BIO=r'biogenic|dental|enamel|\bbone|tooth|teeth|shell|nacre|otolith|coral|echino|urchin|mollus|magnetosom|bacteri|calcul|kidney|urinary|bladder|biolog|organism|skeleton|pearl|spicule|statolith|chiton|limpet|diatom|alga|biomin'
SYN=r'synthe|prepared|\bgrown\b'
THEO=r'ab initio|theoretical|first-principles|\bdft\b|calculation'
rows=[]
for ph,names in PH.items():
    fs=FILES.get(ph,[ph+'.csv'])
    d=pd.concat([pd.read_csv(f,comment='#',low_memory=False) for f in fs if glob.glob(f)],ignore_index=True).drop_duplicates('file')
    d=d[d.mineral.fillna('').str.lower().str.strip().isin(names)]
    for _,r in d.iterrows():
        txt=(str(r.title)+' '+str(r.compoundsource)).lower()
        if re.search(THEO,txt): o='theoretical'
        elif re.search(SYN,txt): o='synthetic'
        elif re.search(BIO,txt): o='biogenic'
        else: o='geogenic_or_unspecified'
        g=gemmi.find_spacegroup_by_name(str(r.sg).replace(' :H','').replace(' RS','').replace(':H',''))
        rows.append(dict(phase=ph,cod=int(r.file),mineral=r.mineral,sg=r.sg,sgnum=g.number if g else None,
            centro=g.is_centrosymmetric() if g else None,sohncke=g.is_sohncke() if g else None,origin=o,
            a=r.a,b=r.b,c=r.c,beta=r.beta,celltemp=r.celltemp,cellpressure=r.cellpressure,title=str(r.title)[:160],source=str(r.compoundsource)[:80],year=r.year,doi=r.doi))
T=pd.DataFrame(rows); T.to_csv('cod_biomineral_entries_labelled.csv',index=False)
print(T.groupby(['phase','origin']).size().unstack(fill_value=0))
print(T[T.origin=='biogenic'][['phase','cod','mineral','sg','title','source']].to_string())
s=T.groupby(['phase','origin']).sgnum.agg(lambda x:sorted(set(int(v) for v in x.dropna()))).unstack()
print(s.to_string())
