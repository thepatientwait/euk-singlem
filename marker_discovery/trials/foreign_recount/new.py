import sys,yaml,collections,os
sys.path.insert(0,'scripts'); from marker_lib import safe,usable_groups,with_foreign
T=os.path.dirname(os.path.abspath(__file__)); B='/flash/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n150/orthofinder/Results_discovery'
U=yaml.safe_load(open('config.yaml'))['markers']['usable']|{'min_species':4}
def rd(p,genes=False):
    C={};G={}
    with open(p) as h:
        sp=next(h).rstrip('\n').split('\t')[1:]
        for l in h:
            g,*c=l.rstrip('\n').split('\t'); C[g]={s:len(x.split(', ')) for s,x in zip(sp,c) if x.strip()}
            if genes:
                for x in c:
                    for y in x.split(', '):
                        if y: G[safe(y)]=g
    return C,G
full,_=rd(B+'/Orthogroups/Orthogroups.tsv'); cut,G=rd(T+'/Orthogroups.tsv',True)
F=collections.defaultdict(set)
for l in open(T+'/foreign_hits.tsv'):
    a,b=l.split('\t')[:2]; g=G.get(safe(b)); 
    if g: F[g].add(a.split('|')[0])
a,b,c=usable_groups(full,**U),usable_groups(cut,**U),usable_groups(with_foreign(cut,F),**U)
new=b-a
for k in(4,20,75):
    z=lambda s:{g for g in s if len(cut[g])>=k}
    n=z(new); print(f'families in >={k} species: single-copy before removal {len({g for g in a if len(full[g])>=k})}, after {len(z(b))}, newly single-copy {len(n)}, of these caught by re-counting {len(n-c)}; also rejected although fine before {len((z(b)&a)-c)}')
truth=dict(l.split() for l in open(T+'/truth.tsv')); hit={}
for l in open(T+'/foreign_hits.tsv'):
    q,m=l.split('\t')[:2]; hit[safe(q.split('|',1)[1])]=G.get(safe(m))
for lo,hi in((1,4),(4,20),(20,75),(75,999)):
    v=[(hit.get(q),g) for q,g in truth.items() if g in cut and lo<=len(cut[g])<hi]; print('family size',lo,hi,'n',len(v),'right',f'{sum(x==g for x,g in v)/len(v):.0%}','unassigned',f'{sum(x is None for x,_ in v)/len(v):.0%}')
