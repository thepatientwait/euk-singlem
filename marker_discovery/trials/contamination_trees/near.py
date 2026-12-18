src=open('/flash/SzollosiU/joshua-mitchell/tmp/contam/verdict.py').read().split('def go(f)')[0]
exec(src)
import statistics as st
pct={r['id']:float(r['foreign_pct']) for r in csv.DictReader(open('/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery/species_scaling/protist_rich_contamination.tsv'),delimiter='\t')}
BAD={'EP00970','EP00490'}
def go(f):
    nb,name=parse(open(f).read()); g=os.path.basename(f)[:-4]; out=[]
    for c,nm in name.items():
        ds=nm.split('|')[0]
        if ds not in test or ds in BAD: continue
        fe=FE.get(nm); dist={c:0.};todo=[c]
        for x in todo:
            for y,L in nb[x]:
                if y not in dist: dist[y]=dist[x]+L;todo.append(y)
        near=sorted((dist[n],name[n].split('|')[0]) for n in name if name[n].split('|')[0]!=ds and name[n].split('|')[0] in PANEL)
        def group(skip): 
            z=[(d,K[x]) for d,x in near if x!=skip]; return z[0][1] if z else None
        # control: the species' own group, closest own dataset left out
        o=[x for d,x in near if K[x]==K[ds]]
        ctl=(group(o[0])==K[ds]) if len(set(o))>=2 else None
        foreign=own=None
        if fe:
            s=fe['source']; left={x for d,x in near if K[x]==s and x!=fe['source_dataset']}
            if left: h=group(fe['source_dataset']); foreign='source' if h==s else 'own' if h==K[ds] else 'other'
        out.append((g,nm,ds,ctl,foreign))
    return out
with mp.Pool(16) as p: R=[x for o in p.imap_unordered(go,glob.glob(W+'trees/*.nwk')) for x in o]
c=[r[3] for r in R if pct[r[2]]<.1 and r[3] is not None and r[1] not in FE]
print(f'control: genuine copies next to own group {sum(c)/len(c):.0%} (n={len(c)})')
by=collections.defaultdict(list)
for r in R:
    if pct[r[2]]<.1 and r[3] is not None and r[1] not in FE: by[K[r[2]]].append(r[3])
print({k:f'{sum(v)/len(v):.0%}' for k,v in by.items() if len(v)>30})
def line(n,rs):
    t=len(rs) or 1; q=collections.Counter(r[4] for r in rs); print(f'{n:34} n={len(rs):4} source {q["source"]/t:.0%} own {q["own"]/t:.0%} other {q["other"]/t:.0%}')
X=[r for r in R if r[4]]
fe=lambda r:FE[r[1]]
for nme,t in(('has own hit',lambda r:float(fe(r)['own_bits'])>0),('no own hit',lambda r:float(fe(r)['own_bits'])==0)):
    for a,b in((50,60),(60,65),(65,70),(70,75),(75,80),(80,85),(85,90),(90,95),(95,101)):
        line(f'{nme} {a}-{b}',[r for r in X if t(r) and a<=float(fe(r)['identity'])<b])
for a,b in((1,1.05),(1.05,1.1),(1.1,1.15),(1.15,1.3),(1.3,99)): line(f'ratio {a}-{b}',[r for r in X if float(fe(r)['own_bits'])>0 and a<=float(fe(r)['bits'])/float(fe(r)['own_bits'])<b])
for s in('EP00455','EP00164','EP00128','EP00300','EP01137','EP00276','EP00003','EP00163','EP00744','EP00004'):
    line(D[s]['name']+' id>=70',[r for r in X if r[2]==s and float(fe(r)['identity'])>=70])
# cutoffs and coverage
E='/flash/SzollosiU/joshua-mitchell/tmp/euk_score/'
fr=collections.Counter((q.split('|')[0],r['source']) for q,r in FE.items() if float(r['identity'])>=70 and int(r['support'])>=2)
M=collections.defaultdict(lambda:collections.defaultdict(set))
allc=collections.defaultdict(set)
for f in glob.glob(W+'trees/*.faa'):
    g=os.path.basename(f)[:-4]
    for l in open(f):
        if l[0]=='>':
            q=l[1:].strip(); s=q.split('|')[0]
            if s in test: M[s][g].add(q)
def dropset(t,ratio,tl):
    o=set()
    for q,r in FE.items():
        s=q.split('|')[0]; p=float(r['identity']); ob=float(r['own_bits']); b=float(r['bits'])
        if int(r['groups85'])>=3: continue
        if p<(t if ob>0 else tl) or b<ratio*ob: continue
        if fr[r['source_dataset'],K[s]]>=20 and fr[r['source_dataset'],K[s]]>2*fr[s,r['source']] and int(r['support'])<2: continue
        o.add(q)
    return o
print('id(with own hit) ratio id(no own hit) | dropped | %all | broad median after | species losing >=10 | worst | species <50')
base={s:len(v) for s,v in M.items() if s not in BAD}; print('before',st.median(base.values()),sum(x<50 for x in base.values()))
for t,ra,tl in((95,1.15,95),(85,1.15,85),(70,1.15,85),(70,1.15,80),(70,1.15,70),(70,1.05,80),(70,1.05,70),(60,1.05,70),(60,1.05,60),(50,1.0,50)):
    o=dropset(t,ra,tl); a={s:sum(bool(v-o) for v in M[s].values()) for s in base}; loss={s:base[s]-a[s] for s in base}
    w=sorted(loss,key=loss.get,reverse=True)[:4]
    print(t,ra,tl,'|',len(o),f'{len(o)/3947174:.1%}','|',st.median(a.values()),'|',sum(x>=10 for x in loss.values()),'|',[(D[s]['name'],base[s],a[s]) for s in w],'|',sum(x<50 for x in a.values()))
