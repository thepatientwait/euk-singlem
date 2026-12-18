import sys,csv,glob,collections,statistics as st
sys.path.insert(0,'scripts')
import marker_lib as m
OG,TREE=sys.argv[1:3]
T='/flash/SzollosiU/joshua-mitchell/tmp/select_test/n150/'
risk={r['group']:r for r in csv.DictReader(open(T+'paralog_risk.tsv'),delimiter='\t')}
cov={r['id']:r for r in csv.DictReader(open(T+'coverage.tsv'),delimiter='\t')}
D,C=m.read_tree(open(TREE).read())
copies={}
h=open(OG); sp=next(h).rstrip('\n').split('\t')[1:]
for l in h:
    g,*c=l.rstrip('\n').split('\t'); copies[g]={s:len(x.split(', ')) for s,x in zip(sp,c) if x.strip()}
W=m.species_weights(sp,D,.5)
king={s:cov[s]['kingdom'] or 'protist' for s in sp}
print('weights',{k:[round(f([W[s] for s in sp if king[s]==k]),2) for f in (min,st.median,max)] for k in set(king.values())})
def prep(gs,f=.5):
    single={g:{s for s,n in copies[g].items() if n==1} for g in gs}
    return {g:sorted(p) for g,p in single.items() if p and m.clade_fill(p,C)>=f}
low=[g for g in risk if float(risk[g]['paralog_risk'])<.25]
G=prep(low); R={g:[x for x in risk[g]['rivals'].split(',') if x] for g in risk}
# tiny groups: 2-3 species, single copy in all
tiny={k:[g for g,p in copies.items() if len(p)==k and all(n==1 for n in p.values())] for k in (2,3)}
for k in (2,3):
    full=[g for g in tiny[k] if m.clade_fill(set(copies[g]),C)>=.99]
    print('groups in',k,'species:',len(tiny[k]),'exactly filling a clade:',len(full))
def run(name,groups,ok):
    # same greedy as marker_lib, with ok(short species, group) in place of min_need
    import heapq
    n=dict.fromkeys(sp,0); conf=collections.defaultdict(set)
    for g in groups:
        for o in R.get(g,[]): conf[g].add(o); conf[o].add(g)
    def gain(g):
        sh=[s for s in groups[g] if n[s]<100]; fu=[s for s in groups[g] if n[s]>=100]
        return sum(W[s] for s in sh)-.5*sum(W[s] for s in fu),sh
    q=[(-gain(g)[0],g) for g in groups]; heapq.heapify(q); P=[];tk=set()
    while q:
        _,g=heapq.heappop(q); v,sh=gain(g)
        if v<=0 or not ok(sh) or conf[g]&tk: continue
        if q and (-v,g)>q[0]: heapq.heappush(q,(-v,g)); continue
        P.append(g);tk.add(g)
        for s in groups[g]: n[s]+=1
    med=lambda k:st.median([n[s] for s in sp if king[s]==k])
    pr=[s for s in sp if king[s]=='protist']
    print(f'{name:34}',len(P),'markers; median',{k[:6]:med(k) for k in sorted(set(king.values()))},'protists<50:',sum(n[s]<50 for s in pr),'min',min(n.values()),'| markers <=3 sp:',sum(len(groups[g])<=3 for g in P),'<10 sp:',sum(len(groups[g])<10 for g in P))
    return n
base=run('min_need 4 (now)',G,lambda sh:len(sh)>=4)
for k in (3,2,1): x=run(f'min_need {k}',G,lambda sh:len(sh)>=k)
for w in (5,4,3,2.5,2,1.5): run(f'weight of short >= {w}',G,lambda sh:sum(W[s] for s in sh)>=w)
G2=dict(G); G2.update(prep(tiny[2]+tiny[3]))
b=run('2-3 species groups too, need 2',G2,lambda sh:len(sh)>=2)
small=[c for c in C if len(c) in(2,3)]
iso=[s for s in sp if king[s]=='protist']
print('worst protists: now -> need2 -> +tiny')
for s in sorted(iso,key=base.get)[:14]: print(cov[s]['name'],base[s],x[s],b[s],cov[s]['nearest_distance'])
print('-----')
full=[g for k in (2,3) for g in tiny[k] if m.clade_fill(set(copies[g]),C)>=.99 and set(copies[g]) in C]
print('tiny groups equal to a whole clade',len(full),'in',len({frozenset(copies[g]) for g in full}),'clades; by kingdom',collections.Counter('/'.join(sorted({king[s] for s in copies[g]})) for g in full))
G3=dict(G); G3.update({g:sorted(copies[g]) for g in full})
run('rule as proposed (all n of n)',G3,lambda sh:len(sh)>=2)
pc=[c for c in C if len(c) in(2,3) and all(king[s]=='protist' for s in c)]
cnt=collections.Counter(frozenset(copies[g]) for g in full)
print('protist clades of 2-3:',len(pc),'with >=1 private group:',sum(cnt[frozenset(c)]>0 for c in pc))
for c in pc: print(len(c),cnt[frozenset(c)],round(max(D[a,b] for a in c for b in c if a!=b),2),[cov[s]['name'] for s in c],'have now',[base[s] for s in c])
size=lambda g:len(next(c for c in C if len(c&set(G0[g]))>=.8*len(G0[g])))
G0=prep(low,0)
for f in (.5,.6,.7,.8):
    run(f'fill {f} everywhere',{g:p for g,p in G0.items() if m.clade_fill(set(p),C)>=f},lambda sh:len(sh)>=4)
    run(f'fill {f} if clade>=20 else .5',{g:p for g,p in G0.items() if m.clade_fill(set(p),C)>=(f if size(g)>=20 else .5)},lambda sh:len(sh)>=4)
