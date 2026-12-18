import sys,types,yaml,runpy,builtins,os,logging
n,script,out=sys.argv[1:]; M=os.path.expanduser('~/phd/euk-singlem/marker_discovery'); sys.path.insert(0,M+'/scripts')
R=f'/bucket/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n{n}/orthofinder/Results_discovery'; c=yaml.safe_load(open(M+'/config.yaml'))['markers']; os.makedirs(out,exist_ok=True)
class L(list):
    def get(self,*a): return None
builtins.snakemake=types.SimpleNamespace(threads=32,log=L([out+'/log']),params=dict(c,working=R+'/WorkingDirectory'),
 input=dict(orthogroups=R+'/Orthogroups/Orthogroups.tsv',tree=R+'/Species_Tree/SpeciesTree_rooted_node_labels.txt',risk=out+'/paralog_risk.tsv',species=f'{M}/species_scaling/n{n}.tsv'),
 output=dict(risk=out+'/paralog_risk.tsv',markers=out+'/markers.tsv',coverage=out+'/coverage.tsv'))
runpy.run_path(f'{M}/scripts/{script}.py',run_name='__main__')
