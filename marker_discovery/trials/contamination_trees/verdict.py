# where each tested copy sits: nested in another group, in its own group, or unresolved
import sys,os,csv,glob,re,collections,multiprocessing as mp
sys.setrecursionlimit(100000)
W='/flash/SzollosiU/joshua-mitchell/tmp/contam/'
exec(open(W+'feat.py').read().split('def flush')[0])
PANEL=set(open(W+'panel.txt').read().split()); test={l.strip() for l in open(W+'q.txt')}
FE={r['protein']:r for r in csv.DictReader(open(W+'feat.tsv'),delimiter='\t')}
def parse(t):
    nb=collections.defaultdict(list); name={}; st=[]; i=0; last=None; closed=False
    for tok in re.findall(r'[(),;]|:[^(),;]+|[^(),;:\s]+',t):
        if tok=='(': i+=1; st.append(i); closed=False
        elif tok==')': last=st.pop(); closed=True; 
        elif tok==',' or tok==';': closed=False
        elif tok[0]==':':
            if st: L=float(tok[1:]); nb[last].append((st[-1],L)); nb[st[-1]].append((last,L))
        elif not closed: i+=1; last=i; name[i]=tok
    return nb,name
def go(f):
    nb,name=parse(open(f).read()); g=os.path.basename(f)[:-4]; out=[]
    for c,nm in name.items():
        ds=nm.split('|')[0]
        if ds not in test: continue
        fe=FE.get(nm); skip={ds}|({fe['source_dataset']} if fe else set())
        ok=lambda n:(lambda d:d in PANEL and d not in skip)(name[n].split('|')[0])
        par={c:None};dist={c:0.};order=[c]
        for x in order:
            for y,L in nb[x]:
                if y not in par: par[y]=x;dist[y]=dist[x]+L;order.append(y)
        cnt=collections.defaultdict(collections.Counter)
        for x in reversed(order):
            if x in name and x!=c and ok(x): cnt[x][K[name[x].split('|')[0]]]+=1
            if par[x] is not None: cnt[par[x]].update(cnt[x])
        far=max((n for n in name if n!=c and ok(n)),key=lambda n:dist[n],default=None)
        if far is None: continue
        path=[far]
        while path[-1]!=c: path.append(par[path[-1]])
        path.reverse(); S=[]
        for a,b in zip(path[1:],path[2:]):
            s=cnt[a]-cnt[b]
            if sum(s.values()): S.append(s)
            if len(S)==2: break
        top=[s.most_common(1)[0] for s in S]
        dom=[k if n>=.8*sum(s.values()) else None for (k,n),s in zip(top,S)]
        v=dom[0] if len(dom)==2 and dom[0] and dom[0]==dom[1] else None
        out.append((g,nm,K[ds],'own' if v==K[ds] else v or 'unresolved'))
    return out
with mp.Pool(16) as p, open(W+'verdict.tsv','w') as f:
    f.write('group\tprotein\town\tverdict\n')
    for o in p.imap_unordered(go,glob.glob(W+'trees/*.nwk')): f.writelines('\t'.join(r)+'\n' for r in o)
