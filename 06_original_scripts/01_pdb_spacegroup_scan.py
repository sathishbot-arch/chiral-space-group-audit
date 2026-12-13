"""Full per-space-group scan of protein-containing X-ray PDB entries via RCSB Search API facets (run 30 Nov 2026)."""
import json,urllib.request,gemmi
q={"query":{"type":"group","logical_operator":"and","nodes":[
 {"type":"terminal","service":"text","parameters":{"attribute":"exptl.method","operator":"exact_match","value":"X-RAY DIFFRACTION"}},
 {"type":"terminal","service":"text","parameters":{"attribute":"entity_poly.rcsb_entity_polymer_type","operator":"exact_match","value":"Protein"}}]},
 "return_type":"entry","request_options":{"paginate":{"start":0,"rows":0},"facets":[{"name":"sg","aggregation_type":"terms","attribute":"symmetry.space_group_name_H_M","min_interval_population":1,"max_num_intervals":1000}]}}
r=json.load(urllib.request.urlopen(urllib.request.Request("https://search.rcsb.org/rcsbsearch/v2/query",data=json.dumps(q).encode(),headers={"Content-Type":"application/json"}),timeout=120))
json.dump(r,open('chiral_pdb_facets_raw.json','w'))
B=r['facets'][0]['buckets']; tot=r['total_count']
def G(s): return gemmi.find_spacegroup_by_name(s)
def k(g): return 'unparsed' if g is None else ('centro' if g.is_centrosymmetric() else ('sohncke' if g.is_sohncke() else 'noncentro_nonsohncke'))
c={'sohncke':0,'centro':0,'noncentro_nonsohncke':0,'unparsed':0}; det={}; nums=set(); cs={}; enant=0
for b in B:
    s,n=b['label'],b['population']; g=G(s); kk=k(g); c[kk]+=n
    if kk!='sohncke': det[s]=[kk,n]
    if g:
        nums.add(g.number); cs[g.crystal_system_str()]=cs.get(g.crystal_system_str(),0)+n
        if g.is_sohncke() and g.is_enantiomorphic(): enant+=n
top=[(b['label'],b['population'],round(100*b['population']/tot,2)) for b in sorted(B,key=lambda b:-b['population'])[:12]]
out=dict(date='2026-11-30',total=tot,with_sg=sum(b['population'] for b in B),classes=c,non_sohncke=det,distinct_sg_numbers=len(nums),distinct_symbols=len(B),top12=top,crystal_systems=cs,enantiomorphic_sohncke=enant)
json.dump(out,open('chiral_pdb_fullscan.json','w'),indent=1); print(json.dumps(out,indent=1))
