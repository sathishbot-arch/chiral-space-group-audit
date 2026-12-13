import json, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9})
P=json.load(open('chiral_pdb_fullscan.json')); D=json.load(open('chiral_pdb_dedup.json')); C=json.load(open('chiral_minerals/cod_summary.json'))
def tri(c): return [c.get('sohncke',0), c.get('noncentro_nonsohncke',0), c.get('centro',0)]
t=C['table']  # cls -> origin -> n
def cod(o): return [t['sohncke'].get(o,0), t['noncentro_nonsohncke'].get(o,0), t['centro'].get(o,0)]
rows=[('PDB proteins\n(all X-ray entries)\nn = %d'%P['total'], tri(P['classes'])),
      ('PDB proteins\n(1 per 30%% cluster)\nn = %d'%D['one_per_c30']['n'], tri(D['one_per_c30']['classes'])),
      ('Curated crystalline\nbiominerals (phases)\nn = 22', [1,4,17]),
      ('COD entries:\nbiogenic\nn = %d'%sum(cod('biogenic')), cod('biogenic')),
      ('COD entries:\ngeogenic/unspecified\nn = %d'%sum(cod('geogenic_or_unspecified')), cod('geogenic_or_unspecified')),
      ('COD entries:\nsynthetic\nn = %d'%sum(cod('synthetic')), cod('synthetic'))]
fig,ax=plt.subplots(figsize=(7.2,3.6))
cols=['#1b9e77','#d95f02','#7570b3']; labs=['Sohncke (chiral-compatible)','Non-centrosymmetric, non-Sohncke','Centrosymmetric']
for i,(lab,v) in enumerate(rows):
    s=sum(v); left=0
    for j,x in enumerate(v):
        w=100*x/s; ax.barh(i,w,left=left,color=cols[j],label=labs[j] if i==0 else None,edgecolor='white',linewidth=.5); left+=w
    ax.text(101,i,('%.2f%% / %.2f%% / %.2f%%' if i<2 else '%.1f%% / %.1f%% / %.1f%%')%tuple(100*x/s for x in v),va='center',fontsize=7)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows],fontsize=7); ax.invert_yaxis()
ax.set_xlim(0,100); ax.set_xlabel('Share of entries or phases (%)'); ax.legend(loc='upper center',bbox_to_anchor=(.45,-.17),ncol=3,fontsize=7,frameon=False)
for s in ['top','right']: ax.spines[s].set_visible(False)
plt.tight_layout(); plt.savefig('chiral_figures/Fig1_symmetry_classes_600dpi.png',dpi=600,bbox_inches='tight'); plt.close()
# Fig2 enamel vs synthetic HAp
T=pd.read_csv('chiral_minerals/cod_biomineral_entries_labelled.csv'); h=T[(T.phase=='Hydroxylapatite')&T.title.str.contains('human dental enamel')]
fig,axs=plt.subplots(1,2,figsize=(6,2.8))
for ax,p,lab in zip(axs,['a','c'],['a axis (Å)','c axis (Å)']):
    for k,(o,col,name) in enumerate([('synthetic','#7570b3','Synthetic\n(same study)'),('biogenic','#1b9e77','Human enamel')]):
        y=h[h.origin==o][p].values; x=[k+((i%5)-2)*0.05 for i in range(len(y))]
        ax.scatter(x,y,s=14,color=col,alpha=.85); ax.hlines(pd.Series(y).median(),k-.25,k+.25,color='k',lw=1)
    ax.set_xticks([0,1]); ax.set_xticklabels(['Synthetic\n(same study)','Human enamel']); ax.set_ylabel(lab); ax.set_xlim(-.6,1.6)
    for s in ['top','right']: ax.spines[s].set_visible(False)
axs[0].set_title('a: Mann–Whitney p = %.3f'%C['hap_cells']['a']['p'],fontsize=8); axs[1].set_title('c: Mann–Whitney p = %.2f'%C['hap_cells']['c']['p'],fontsize=8)
plt.tight_layout(); plt.savefig('chiral_figures/Fig2_enamel_vs_synthetic_HAp_cells_600dpi.png',dpi=600,bbox_inches='tight'); plt.close()
# Fig3 symmetry ladder schematic
fig,ax=plt.subplots(figsize=(7.2,3.4)); ax.axis('off')
levels=['Building block','Crystal lattice\n(space group)','Lattice strain,\ndefects, inclusions','Surfaces and steps','Crystal shape and\nhierarchy']
prot=['Chiral (L-amino acids)','Sohncke only\n(99.97% of PDB)','Solvent channels,\ndisorder','Chiral contact\nsurfaces','Chiral by default']
mine=['Achiral ions\n(Ca²⁺, CO₃²⁻, PO₄³⁻)','Mostly centrosymmetric\n(R-3c, Pmcn, P6₃/m)','Occluded proteins,\nanisotropic distortion','Chiral steps on\nachiral calcite','Handed calcite and\nvaterite forms']
ev=['Molecular','This work','Pokroy et al.;\nBerman et al.','Orme et al.;\nHazen & Sholl','Orme et al.;\nJiang et al.']
for i,l in enumerate(levels):
    y=1-i*0.2
    ax.text(0.0,y,l,fontsize=7.5,weight='bold',va='center')
    for x,txt,col in [(0.40,prot[i],'#e5f5f0'),(0.66,mine[i],'#fdebd8'),(0.90,ev[i],'#eeeeee')]:
        ax.text(x,y,txt,fontsize=7,va='center',ha='center',bbox=dict(boxstyle='round,pad=0.3',fc=col,ec='grey',lw=.5))
for x,h in [(0.40,'Protein crystals'),(0.66,'Biominerals'),(0.90,'Key evidence')]: ax.text(x,1.13,h,ha='center',fontsize=8.5,weight='bold')
ax.set_ylim(0.1,1.2); ax.set_xlim(0,1)
plt.savefig('chiral_figures/Fig3_symmetry_ladder_600dpi.png',dpi=600,bbox_inches='tight'); plt.close()
print('ok')
