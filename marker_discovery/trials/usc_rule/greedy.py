import pickle,sys,os,csv,math,heapq,collections,statistics as st
W=os.path.dirname(os.path.abspath(__file__)); M=os.path.expanduser('~/phd/euk-singlem/marker_discovery')
def tree(n):
    t=open(f'/bucket/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n{n}/orthofinder/Results_discovery/Species_Tree/SpeciesTree_rooted.txt').read().strip().rstrip(';')
    dist={}; 
    def parse(i):   # -> tips {name: depth}, next index
        if t[i]=='(':
            tips={}; i+=1
            while True:
                sub,i=parse(i)
                for a,x in tips.items():
                    for b,y in sub.items(): dist[a,b]=dist[b,a]=x+y
                tips.update(sub)
                if t[i]==',': i+=1; continue
                i+=1; break
            name=None
        else:
            j=i
            while t[j] not in ':,()': j+=1
            name=t[i:j]; i=j; tips={name:0.}
        while i<len(t) and t[i] not in ':,()': i+=1
        L=0.
        if i<len(t) and t[i]==':':
            j=i+1
            while j<len(t) and t[j] not in ',()': j+=1
            L=float(t[i+1:j]); i=j
        return {a:x+L for a,x in tips.items()},i
    parse(0); return dist
def load(n):
    d=pickle.load(open(f'{W}/all{n}.pkl','rb')); d['rows_by']=collections.defaultdict(list)
    for r in d['rows']: d['rows_by'][r[0]].append(r)
    meta={r['id']:r for r in csv.DictReader(open(f'{M}/species_scaling/n{n}.tsv'),delimiter='\t')}
    d['king']=[meta[s]['kingdom'] or 'Protists' for s in d['sp']]; d['meta']=meta
    dist=tree(n); sp=d['sp']; assert all((a,b) in dist for a in sp for b in sp if a!=b)
    d['dist']=dist
    d['w']=[1/(1+sum(math.exp(-dist[a,b]/.5) for b in sp if b!=a)) for a in sp]
    m=sum(d['w'])/n; d['w']=[x/m for x in d['w']]
    d['g']={}
    for x,c in d['copies'].items():
        r=d['rows_by'][x]; L=len(r)
        conf=collections.Counter()
        for q in r:
            if q[3]>q[2]: conf[q[5]]+=1
            if q[4]>q[2]: conf[q[6]]+=1
        d['g'][x]=dict(sp=[s for s,v in c.items() if v==1],n=len(c),par=sum(q[3]>q[2] for q in r)/L,mis=sum(q[4]>q[2] for q in r)/L,conf={y for y,k in conf.items() if y>=0 and k>=.25*L})
    return d
def greedy(d,K,weights=True,lam=0.,min_need=4,maxpar=.25,avoid=True,maxmis=1.01):
    w=d['w'] if weights else [1]*len(d['sp']); cov=[0]*len(w); G={x:g for x,g in d['g'].items() if g['par']<maxpar and g['mis']<maxmis}
    def gain(g):
        need=[s for s in g['sp'] if cov[s]<K]
        return (sum(w[s] for s in need)-lam*sum(w[s] for s in g['sp'] if cov[s]>=K),len(need))
    heap=[(-gain(g)[0],x) for x,g in G.items()]; heapq.heapify(heap); chosen=[]; cs=set()
    back=collections.defaultdict(set)
    for x,g in G.items():
        for y in g['conf']: back[y].add(x)
    while heap:
        _,x=heapq.heappop(heap); g=G[x]
        if avoid and (g['conf']&cs or back[x]&cs): continue
        v,k=gain(g)
        if v<=0 or k<min_need: continue        # gains only fall as species fill up
        if heap and -v>heap[0][0]+1e-12: heapq.heappush(heap,(-v,x)); continue
        chosen.append((x,v,k)); cs.add(x)
        for s in g['sp']: cov[s]+=1
    return chosen,cov
KS=['Metazoa','Fungi','Viridiplantae','Protists']
def show(d,label,ch,cov,K):
    q=lambda v:'%3d/%3d/%3d'%(min(v),st.median(v),max(v))
    n=[d['g'][x]['n'] for x,_,_ in ch]
    print('%-34s markers %5d | cov min/med/max '%(label,len(ch))+' '.join(f"{k[:5]} {q([c for c,z in zip(cov,d['king']) if z==k])}" for k in KS)+f" | species at target {sum(c>=K for c in cov)}/{len(cov)} | sizes >=50%:{sum(x>=.5*len(cov) for x in n)} 10-50%:{sum(.1*len(cov)<=x<.5*len(cov) for x in n)} <10%:{sum(x<.1*len(cov) for x in n)}")
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        d=load(n); G=d['g']; print(f'== n{n} usable groups {len(G)}, paralog risk<25%: {sum(g["par"]<.25 for g in G.values())}; weight share by kingdom (species share):',{k:(round(sum(w for w,z in zip(d['w'],d['king']) if z==k)/n,2),round(d['king'].count(k)/n,2)) for k in KS})
        # no limit: what is there at all
        c=[0]*n
        for g in G.values():
            if g['par']<.25:
                for s in g['sp']: c[s]+=1
        show(d,'everything usable',[(x,0,0) for x,g in G.items() if g['par']<.25],c,10**9)
        for K in (50,100,200):
            for lab,kw in (('plain',dict(weights=False)),('weighted',{}),('weighted, penalty 0.5',dict(lam=.5)),('weighted, penalty 1',dict(lam=1.)),('weighted, pen .5, strict risk',dict(lam=.5,maxmis=.25))):
                ch,cov=greedy(d,K,**kw); show(d,f'K={K} {lab}',ch,cov,K)
