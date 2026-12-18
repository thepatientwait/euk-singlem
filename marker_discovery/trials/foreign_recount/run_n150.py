import sys,types,yaml,runpy,os
sys.path.insert(0,'scripts')
c=yaml.safe_load(open('config.yaml'))['markers']; T=os.path.dirname(os.path.abspath(__file__))
R='/flash/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n150/orthofinder/Results_discovery'
import builtins
def go(script,**k):
    builtins.snakemake=types.SimpleNamespace(log=[f'{T}/{script}.log'],**k); runpy.run_path(f'scripts/{script}.py',run_name='__main__')
og=f'{R}/Orthogroups/Orthogroups.tsv'
go('paralog_risk',input={'orthogroups':og},params={'working':f'{R}/WorkingDirectory','usable':c['usable'],'rival_share':c['rival_share']},threads=32,output={'risk':f'{T}/paralog_risk.tsv'})
go('select_markers',input={'orthogroups':og,'tree':f'{R}/Species_Tree/SpeciesTree_rooted_node_labels.txt','risk':f'{T}/paralog_risk.tsv','species':'species_scaling/n150.tsv'},params=c,threads=1,output={k:f'{T}/{k}.tsv' for k in('markers','coverage','private')})
