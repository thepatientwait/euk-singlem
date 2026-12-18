# features of every protein of the 213 whose best foreign hit beats its best own-group hit (no identity cutoff beyond the search's 50%)
import csv,gzip,collections,multiprocessing as mp
W='/flash/SzollosiU/joshua-mitchell/tmp/contam/'
SPLIT={'Metazoa','Fungi','Ochrophyta','Dinoflagellata','Ciliophora','Apicomplexa'}
D={r['dataset']:r for r in csv.DictReader(open(W+'datasets.tsv'),delimiter='\t')}
K={d:(r['group'] if r['group'] in SPLIT else r['supergroup']) for d,r in D.items()}
def flush(q,h,out):
    ds=q.split('|')[0]; own=K[ds]; best={}
    if h[0][2]<100: return
    for d,pid,ql,ln,b in h:
        if d!=ds and ln>=80 and (d not in best or b>best[d][1]): best[d]=(pid,b)
    bo=max([b for d,(p,b) in best.items() if K[d]==own],default=0)
    fk=collections.defaultdict(list)
    for d,(p,b) in best.items():
        if K[d]!=own: fk[K[d]].append((b,p,d))
    if not fk: return
    key,l=max(fk.items(),key=lambda x:max(x[1])); l.sort(reverse=True); b,p,d=l[0]
    if b<=bo: return
    out.append((q,key,d,p,b,bo,sum(x[0]>1.1*bo and x[1]>=.8*p for x in l),sum(max(x[1] for x in v)>=85 for v in fk.values())))
def work(i):
    out=[];cur=None;h=[]
    for l in gzip.open(f'{W}hits{i}.tsv.gz','rt'):
        q,s,p,ln,ql,b=l.split('\t')
        if q!=cur:
            if cur: flush(cur,h,out)
            cur=q;h=[]
        h.append((s.split('|')[0],float(p),int(ql),int(ln),float(b)))
    flush(cur,h,out); return out
with mp.Pool(8) as p, open(W+'feat.tsv','w') as f:
    f.write('protein\tsource\tsource_dataset\tidentity\tbits\town_bits\tsupport\tgroups85\n')
    for o in p.map(work,range(8)): f.writelines('\t'.join(map(str,r))+'\n' for r in o)
