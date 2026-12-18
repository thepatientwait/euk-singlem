import sys,types,runpy,builtins,glob,os
sys.path.insert(0,'scripts'); T='/flash/SzollosiU/joshua-mitchell/tmp/select_test/foreign150'
D='/flash/SzollosiU/joshua-mitchell/data/orthodb_v12/odb12v2_og_aa_fasta.gz'
builtins.snakemake=types.SimpleNamespace(log=[T+'/mis_hits.log'],threads=48,input={'orthogroups':T+'/Orthogroups.tsv','markers':T+'/counted_markers.tsv','proteomes':sorted(glob.glob(T+'/prot/*.faa')),'foreign':sorted(glob.glob(T+'/foreign/*.faa')),'orthodb':D,'datasets':'contamination/datasets.tsv'},params={'diamond':os.path.abspath('.pixi/envs/orthofinder/bin/diamond'),'piece':50,'min_bits':40},output={'mis_hits':T+'/mis_hits.tsv','decoys':T+'/decoys.faa'})
runpy.run_path('scripts/mis_hits.py',run_name='__main__')
