import sys,gzip,os,glob,collections,csv
sys.path.insert(0,'scripts'); from marker_lib import safe
T=os.path.dirname(os.path.abspath(__file__)); B='/flash/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n150'
f=set(gzip.open('contamination/foreign_proteins.txt.gz','rt').read().split())
os.makedirs(T+'/prot',exist_ok=True); os.makedirs(T+'/foreign',exist_ok=True); gone=set()
for p in glob.glob(B+'/proteomes/*.faa'):
    n=os.path.basename(p); a=open(f'{T}/prot/{n}','w'); b=open(f'{T}/foreign/{n}','w'); h=a
    for l in open(p):
        if l[0]=='>':
            q=l[1:].split()[0]; h=b if q in f else a
            if h is b: gone.add(safe(q))
        h.write(l)
truth=open(T+'/truth.tsv','w')
with open(B+'/orthofinder/Results_discovery/Orthogroups/Orthogroups.tsv') as i, open(T+'/Orthogroups.tsv','w') as o:
    o.write(next(i))
    for l in i:
        g,*c=l.rstrip('\n').split('\t'); out=[]
        for x in c:
            v=[y for y in x.split(', ') if y]; truth.writelines(f'{safe(y)}\t{g}\n' for y in v if safe(y) in gone); out.append(', '.join(y for y in v if safe(y) not in gone))
        if any(out): o.write('\t'.join([g]+out)+'\n')
print('removed',len(gone),'in n150')
