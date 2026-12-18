import csv,gzip,sys,collections,multiprocessing as mp
W='/flash/SzollosiU/joshua-mitchell/tmp/contam/'
SPLIT={'Metazoa','Fungi','Ochrophyta','Dinoflagellata','Ciliophora','Apicomplexa'}
D={r['dataset']:r for r in csv.DictReader(open(W+'datasets.tsv'),delimiter='\t')}
K={d:(r['group'] if r['group'] in SPLIT else r['supergroup']) for d,r in D.items()}
def flush(q,h,out):
    ds=q.split('|')[0]; own=K[ds]; best={}; 
    if not h or h[0][3]<100: return
    for d,pid,ln,ql,b in h:                       # best hit per dataset
        if d!=ds and ln>=80 and (d not in best or b>best[d][1]): best[d]=(pid,b)
    bo=max([b for d,(p,b) in best.items() if K[d]==own],default=0)
    fk=collections.defaultdict(list)
    for d,(p,b) in best.items():
        if K[d]!=own: fk[K[d]].append((b,p,d))
    if not fk: return
    key,l=max(fk.items(),key=lambda x:max(x[1])); l.sort(reverse=True); b,p,d=l[0]
    if b<1.15*bo or p<70: return
    ident85=sum(max(x[1] for x in v)>=85 for v in fk.values())
    sup=len(l)>1 and l[1][0]>1.1*bo and D[l[1][2]]['genus']!=ds and l[1][1]>=60
    cls='conserved' if ident85>=3 else 'foreign' if sup else 'single'
    out.append((q,cls,key,d,p,b,bo,len(l)))
def work(i):
    out=[];cur=None;h=[]
    for l in gzip.open(f'{W}hits{i}.tsv.gz','rt'):
        q,s,p,ln,ql,b=l.split('\t')
        if q!=cur: 
            if cur: flush(cur,h,out)
            cur=q;h=[]
        h.append((s.split('|')[0],float(p),int(ln),int(ql),float(b)))
    flush(cur,h,out)
    n=collections.Counter();q=None;L=0
    def add():
        if q and L>=100: n[q.split('|')[0]]+=1
    for l in open(f'{W}query{i}.faa'):
        if l[0]=='>': add(); q=l[1:].strip();L=0
        else: L+=len(l)-1
    add(); return out,n
with mp.Pool(8) as p: res=p.map(work,range(8))
N=collections.Counter(); rows=[]
for o,n in res: rows+=o; N.update(n)
with open(W+'flags.tsv','w') as f:
    f.write('protein\tclass\tsource\tsource_dataset\tidentity\tbits\town_bits\tsupport\n'); f.writelines('\t'.join(map(str,r))+'\n' for r in rows)
C=collections.defaultdict(lambda:collections.defaultdict(collections.Counter))
for q,c,k,d,p,*_ in rows:
    s=q.split('|')[0]
    if c=='foreign': C[s]['hi' if p>=90 else 'mid'][k]+=1; C[s]['ds'][d]+=1
    else: C[s][c][k]+=1; 
    if c=='single' and p>=95: C[s]['s95'][d]+=1
T=[]
for s,n in N.items():
    c=C[s]; e=c['hi']+c['mid']; euk=sum(v for k,v in e.items() if k not in('Bacteria','Archaea')); pro=sum(e.values())-euk
    T.append((euk/n,s,D[s]['name'],K[s],n,euk,round(100*euk/n,2),sum(c['hi'].values())-c['hi']['Bacteria']-c['hi']['Archaea'],pro,round(100*pro/n,2),sum(c['s95'].values()),
     '; '.join(f'{k} {v}' for k,v in e.most_common(3)),'; '.join(f"{D[d]['name']} {v}" for d,v in c['ds'].most_common(2)),'; '.join(f"{D[d]['name']} {v}" for d,v in c['s95'].most_common(2))))
T.sort(reverse=True)
with open(W+'summary.tsv','w') as f:
    f.write('id\tname\tgroup\tproteins100\teuk\teuk_pct\teuk90\tprok\tprok_pct\tsingle95\tsources\ttop_datasets\tsingle95_datasets\n')
    for t in T: f.write('\t'.join(map(str,t[1:]))+'\n')
