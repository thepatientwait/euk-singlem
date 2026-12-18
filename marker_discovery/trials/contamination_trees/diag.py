src=open('/flash/SzollosiU/joshua-mitchell/tmp/contam/verdict.py').read().split('with mp.Pool')[0]
src=src.replace("        top=[s.most","        DBG.append((g,nm,[dict(x) for x in S],round(dist[far],2),min(((round(dist[n],2),name[n].split('|')[0]+' '+K[name[n].split('|')[0]]) for n in name if n!=c and name[n].split('|')[0]!=ds),default=None),sorted((round(dist[n],2),K[name[n].split('|')[0]]) for n in name if n!=c and ok(n))[:6]))\n        top=[s.most")
DBG=[]; exec(src)
drop=set(l.strip() for l in open(W+'foreign_proteins.txt'))
for f in sorted(glob.glob(W+'trees/*.nwk'))[:60]: go(f)
import random; random.seed(1)
for pre in('EP00455','EP00164','EP00128','EP00792'):
    v=[d for d in DBG if d[1].startswith(pre) and d[1].split('|',1)[1] in drop]; print('==',pre,len(v))
    for d in random.sample(v,min(6,len(v))): f=FE.get(d[1]); print(d[0],f and (f['source'],f['source_dataset'],f['identity'],f['own_bits']),'sisters',d[2],'far',d[3],'nearest any',d[4],'near',d[5])
