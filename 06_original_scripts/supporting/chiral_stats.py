import json, math
from scipy.stats import fisher_exact, binomtest
from statsmodels.stats.proportion import proportion_confint
P=json.load(open('chiral_pdb_fullscan.json'))['classes']; D=json.load(open('chiral_pdb_dedup.json'))['one_per_c30']['classes']
def h(p1,p2): return 2*math.asin(math.sqrt(p1))-2*math.asin(math.sqrt(p2))
out={}
nP=sum(P.values())-P['unparsed']; sP=P['sohncke']
nD=sum(D.values()); sD=D['sohncke']
out['pdb_sohncke']=[sP,nP,sP/nP,proportion_confint(sP,nP,method='wilson')]
out['pdb_dedup_sohncke']=[sD,nD,sD/nD,proportion_confint(sD,nD,method='wilson')]
out['bio_sohncke']=[1,22,1/22,proportion_confint(1,22,method='wilson')]
out['bio_noncentro']=[5,22,5/22,proportion_confint(5,22,method='wilson')]
out['fisher_dedupPDB_vs_bio_sohncke']=fisher_exact([[sD,nD-sD],[1,21]])
out['cohen_h_dedupPDB_vs_bio']=h(sD/nD,1/22)
out['binom_bio_vs_10pct']=binomtest(1,22,0.10).pvalue
out['cohen_h_bio_vs_10pct']=h(1/22,0.10)
out['fisher_cod_bio_vs_geo_noncentro']=fisher_exact([[0,14],[11,235]])
out['wilson_cod_bio_noncentro']=proportion_confint(0,14,method='wilson')
print(json.dumps(out,indent=1,default=float)); json.dump(out,open('chiral_stats.json','w'),indent=1,default=float)
