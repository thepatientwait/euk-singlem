import sys,types,yaml,runpy,os,builtins,collections
sys.path.insert(0,'scripts'); from marker_lib import safe
from homology_lib import orthofinder_groups
T=os.path.dirname(os.path.abspath(__file__)); B='/flash/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n150/orthofinder/Results_discovery'
G={safe(k):v for k,v in orthofinder_groups(open(T+'/Orthogroups.tsv')).items()}
truth=dict(l.split() for l in open(T+'/truth.tsv')); hit={}
for l in open(T+'/foreign_hits.tsv'):
    a,b=l.split('\t')[:2]; hit[safe(a.split('|',1)[1])]=G.get(safe(b))
live=set(G.values()); x=[(hit.get(q),g) for q,g in truth.items() if g in live]
print('removed proteins whose family still exists',len(x),'assigned',sum(a is not None for a,_ in x),'to the right family',sum(a==g for a,g in x))
c=yaml.safe_load(open('config.yaml'))['markers']
def go(tag,hits):
    builtins.snakemake=types.SimpleNamespace(log=[f'{T}/{tag}.log'],input={'orthogroups':T+'/Orthogroups.tsv','tree':f'{B}/Species_Tree/SpeciesTree_rooted_node_labels.txt','risk':T+'/../private150/paralog_risk.tsv','foreign':hits,'species':'species_scaling/n150.tsv'},params=c,threads=1,output={k:f'{T}/{tag}_{k}.tsv' for k in('markers','coverage','private')})
    runpy.run_path('scripts/select_markers.py',run_name='__main__')
open(T+'/none.tsv','w').close()
which=sys.argv[1]; go(which,T+('/foreign_hits.tsv' if which=='counted' else '/none.tsv'))
