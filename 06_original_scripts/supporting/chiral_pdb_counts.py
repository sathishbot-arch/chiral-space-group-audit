"""Live RCSB PDB counts of protein-containing X-ray entries by space group (run 27 Nov 2026).
Also classifies every space-group symbol in the cached ss2_table_full.csv with gemmi."""
import json, urllib.request, pandas as pd, gemmi
API = "https://search.rcsb.org/rcsbsearch/v2/query"
def t(a, op, v): return {"type":"terminal","service":"text","parameters":{"attribute":a,"operator":op,"value":v}}
def cnt(nodes):
    q={"query":{"type":"group","logical_operator":"and","nodes":nodes},"return_type":"entry","request_options":{"return_counts":True}}
    r=urllib.request.urlopen(urllib.request.Request(API,data=json.dumps(q).encode(),headers={"Content-Type":"application/json"}),timeout=60).read()
    return json.loads(r)["total_count"] if r else 0
XR=t("exptl.method","exact_match","X-RAY DIFFRACTION"); PROT=t("entity_poly.rcsb_entity_polymer_type","exact_match","Protein")
def cls(s):
    g=gemmi.find_spacegroup_by_name(s)
    if g is None: return "unparsed"
    return "centrosymmetric" if g.is_centrosymmetric() else ("sohncke" if g.is_sohncke() else "noncentro_non_sohncke")
if __name__=="__main__":
    tot=cnt([XR,PROT]); out={"total_xray_protein":tot,"by_sg":{}}
    for sg in ["P 21 21 21","P 1 21 1","C 1 2 1","P 1","P -1","P 1 21/c 1","P 1 21/n 1","C 1 2/c 1","I 41/a","H -3","I -4 c 2","P -4 21 c"]:
        out["by_sg"][sg]={"n":cnt([XR,PROT,t("symmetry.space_group_name_H_M","exact_match",sg)]),"class":cls(sg)}
    d=pd.read_csv("ss2_table_full.csv",usecols=["sg"]); u={s:cls(s) for s in d.sg.unique()}
    out["cached_table_classes"]=d.sg.map(u).value_counts().to_dict()
    print(json.dumps(out,indent=1)); json.dump(out,open("chiral_pdb_counts.json","w"),indent=1)
