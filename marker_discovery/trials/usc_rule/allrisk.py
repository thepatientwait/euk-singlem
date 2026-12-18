"""Paralog risk of every group in >=4 species, single-copy in >=90%, >2 copies in <=5%. allrisk.py N PROCS"""
import sys,re,collections,subprocess,pickle,os
from multiprocessing import Pool
sys.path.insert(0,os.path.expanduser('~/phd/euk-singlem/marker_discovery/scripts'))
from homology_lib import orthofinder_groups
n,P=int(sys.argv[1]),int(sys.argv[2]); W=os.path.dirname(os.path.abspath(__file__))
R=f'/bucket/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n{n}/orthofinder/Results_discovery'; WD=R+'/WorkingDirectory'
safe=lambda s: re.sub(r'[^\w.\-]','_',s)
sp=[None]*n
for l in open(WD+'/SpeciesIDs.txt'):
    i,f=l.strip().split(': '); sp[int(i)]=f.rsplit('.',1)[0]
named={safe(g):x for g,x in orthofinder_groups(open(R+'/Orthogroups/Orthogroups.tsv')).items()}
gid={x:k for k,x in enumerate(dict.fromkeys(named.values()))}; gname=list(gid)
grp=[[] for _ in range(n)]; copies=collections.defaultdict(collections.Counter)
for l in open(WD+'/SequenceIDs.txt'):
    i,nm=l.rstrip('\n').split(': ',1); s,g=map(int,i.split('_')); assert g==len(grp[s])
    x=named.get(safe(nm.split()[0])); x=-1 if x is None else gid[x]; grp[s].append(x)
    if x>=0: copies[x][s]+=1
del named
elig={x for x,c in copies.items() if len(c)>=4 and sum(v==1 for v in c.values())>=.9*len(c) and sum(v>2 for v in c.values())<=.05*len(c)}
print(n,'groups',len(copies),'eligible',len(elig),flush=True)
def work(i):
    G=grp[i]; own={}; top={}; orth=collections.defaultdict(list); par={}; mis={}
    for j in range(n):
        H=grp[j]; best={}
        p=subprocess.Popen(['zcat',f'{WD}/Blast{i}_{j}.txt.gz'],stdout=subprocess.PIPE,text=True)
        for l in p.stdout:
            f=l.split('\t'); q=int(f[0].split('_')[1]); x=G[q]
            if x not in elig: continue
            t=int(f[1].split('_')[1]); b=float(f[11])
            if b>top.get(q,0): top[q]=b
            y=H[t]
            if y==x:
                if i==j:
                    if q==t and b>own.get(q,0): own[q]=b
                elif b>best.get((q,t),0): best[q,t]=b
            elif j in copies[x]:
                if b>par.get(q,(0,))[0]: par[q]=(b,y)
            elif b>mis.get(q,(0,))[0]: mis[q]=(b,y)
        assert p.wait()==0,(i,j)
        for (q,t),b in best.items(): orth[q].append(b)
    out=[]
    for q,x in enumerate(G):
        if x not in elig: continue
        o=sorted(orth[q]); m=sum(copies[x].values())-copies[x][i]; o=[0]*(m-len(o))+o; s=own.get(q) or top.get(q,1)
        out.append((x,i,o[len(o)//2]/s,par.get(q,(0,-1))[0]/s,mis.get(q,(0,-1))[0]/s,par.get(q,(0,-1))[1],mis.get(q,(0,-1))[1]))
    return out
if __name__=='__main__':
    rows=[]
    with Pool(P) as pool:
        for k,o in enumerate(pool.imap_unordered(work,range(n))): rows+=o; print(k,end=' ',flush=True)
    pickle.dump(dict(sp=sp,name=gname,copies={x:copies[x] for x in elig},rows=rows),open(f'{W}/all{n}.pkl','wb')); print('\ndone',n,len(rows),flush=True)
