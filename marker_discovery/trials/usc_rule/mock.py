import sys,types,yaml,runpy,builtins
n,out=sys.argv[1:]; M='/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery'
R=f'/flash/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n{n}/orthofinder/Results_discovery'
class L(list):
    def get(self,*a): return None
builtins.snakemake=types.SimpleNamespace(input=dict(orthogroups=R+'/Orthogroups/Orthogroups.tsv',species=f'{M}/species_scaling/n{n}.tsv'),params=dict(working=R+'/WorkingDirectory',markers=yaml.safe_load(open(M+'/config.yaml'))['markers']),threads=16,output=dict(risk=out),log=L([out+'.log']))
sys.path.insert(0,M+'/scripts'); runpy.run_path(M+'/scripts/paralog_risk.py',run_name='__main__')
