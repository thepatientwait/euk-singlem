import csv,os,subprocess,collections,multiprocessing as mp,random
W='/flash/SzollosiU/joshua-mitchell/tmp/contam/'; E='/flash/SzollosiU/joshua-mitchell/tmp/euk_score/'
BIN='/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery/.pixi/envs/orthofinder/bin/'
exec(open(W+'feat.py').read().split('def flush')[0])
test=[l.split()[0] for l in open(W+'q.txt') if l.startswith('EP')]
pct={r['id']:float(r['foreign_pct']) for r in csv.DictReader(open('/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery/species_scaling/protist_rich_contamination.tsv'),delimiter='\t')}
H=collections.defaultdict(lambda:collections.defaultdict(list)); cov=collections.defaultdict(set)
for l in open(E+'hits.tsv'):
    a,b,s=l.split('\t'); d,n=a.split('|'); g=b.split('|')[0]; H[g][d].append((float(s),int(n))); cov[d].add(g)
T1={r['EukProt_ID']:r['Taxogroup2_UniEuk'] for r in csv.DictReader(open('/flash/SzollosiU/joshua-mitchell/data/eukprot_v3/EukProt_included_data_sets.v03.2021_11_22.txt',encoding='latin-1'),delimiter='\t')}
panel=[]
by=collections.defaultdict(lambda:collections.defaultdict(list))
for d in cov:
    if pct.get(d,0)<1 and len(cov[d])>=40: by[K[d]][T1[d]].append(d)
for k,t in by.items():
    for v in t.values(): v.sort(key=lambda d:-len(cov[d]))
    ord_=[v[i] for i in range(200) for v in t.values() if i<len(v)]; panel+=ord_[:12]
panel=set(panel); print(len(panel),'panel datasets',collections.Counter(K[d] for d in panel))
want=collections.defaultdict(dict)   # dataset -> n -> (marker, panel?)
for g in H:
    for d,v in H[g].items():
        v.sort(reverse=True)
        if d in test:
            for i,(s,n) in enumerate(v[:6]): want[d][n]=g
        elif d in panel: want[d][v[0][1]]=g
def pull(d):
    f=[x for x in os.listdir(W+'px/proteins') if x.startswith(d+'_')][0]; n=0;out=[];on=False
    for l in open(W+'px/proteins/'+f):
        if l[0]=='>':
            n+=1; on=n in want[d]
            if on: out.append([want[d][n],f"{d}|{l[1:].split()[0]}",[]])
        elif on: out[-1][2].append(l.strip().replace('*',''))
    return [(g,i,''.join(s)) for g,i,s in out]
def tree(g):
    fa=f'{W}trees/{g}.faa'
    if not os.path.exists(f'{W}trees/{g}.nwk'):
        aln=subprocess.run([BIN+'mafft','--auto','--quiet','--anysymbol',fa],capture_output=True,text=True,check=True).stdout
        S={};k=None
        for l in aln.splitlines():
            if l[0]=='>': k=l[1:];S[k]=[]
            else: S[k].append(l)
        S={k:''.join(v) for k,v in S.items()}; n=len(S)
        c=[i for i,x in enumerate(zip(*S.values())) if x.count('-')<.5*n]
        S={k:''.join(v[i] for i in c) for k,v in S.items()}
        with open(f'{W}trees/{g}.aln','w') as f: f.writelines(f'>{k}\n{v}\n' for k,v in S.items() if len(v)-v.count('-')>=60)
        t=subprocess.run([BIN+'FastTree','-lg','-quiet',f'{W}trees/{g}.aln'],capture_output=True,text=True,check=True).stdout
        open(f'{W}trees/{g}.nwk','w').write(t)
    return g
if __name__=='__main__':
    mp.set_start_method('fork')
    with mp.Pool(100) as p:
        F=collections.defaultdict(list)
        for o in p.imap_unordered(pull,list(want)):
            for g,i,s in o:
                if len(s)>=100: F[g].append((i,s))
        for g,v in F.items():
            with open(f'{W}trees/{g}.faa','w') as f: f.writelines(f">{i}\n{s}\n" for i,s in v)
        print('tips per tree',sorted(map(len,F.values()))[::25],flush=True)
        open(W+'panel.txt','w').write('\n'.join(panel))
        for n,g in enumerate(p.imap_unordered(tree,list(F),chunksize=1),1): print(n,g,flush=True)
    print('DONE')
