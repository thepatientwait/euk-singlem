import sys; sys.argv=['x']; sys.path.insert(0,'/scratch/claude-12060/s/483267358327/scratchpad')
from pool import *
ours=rd('inputs/our_genomes_priority.tsv')
t2t1={x['t2']:x['t1'] for x in pool}; g2={x['name'].split('_')[0]:(x['t1'],x['t2']) for x in pool}
P={x['id']:x for x in pool}; o2={}
for r in full:
    if r['order'] and r['id'] in P: o2.setdefault(r['order'],collections.Counter())[(P[r['id']]['t1'],P[r['id']]['t2'])]+=1
G={'Bacillariophyta':('Ochrophyta','Diatomeae'),'Phaeophyceae':('Ochrophyta','Phaeophyceae'),'Chrysophyceae':('Ochrophyta','Chrysophyceae'),'Synurophyceae':('Ochrophyta','Chrysophyceae'),'Oomycota':('other_Gyrista','Peronosporomycetes'),'Hyphochytriomycetes':('other_Gyrista','Hyphochytriales'),'Ciliophora':('Ciliophora','?'),'Apicomplexa':('Apicomplexa','?'),'Dinophyceae':('Dinoflagellata','Dinophyceae'),'Foraminifera':('Foraminifera','Foraminifera'),'Parabasalia':('Parabasalia','Parabasalia'),'Fornicata':('Fornicata','Fornicata'),'Heterolobosea':('Heterolobosea','Heterolobosea'),'Haptophyta':('Prymnesiophyceae','Prymnesiophyceae'),'Cryptophyceae':('Cryptomonadales','Cryptomonadales'),'Endomyxa':('Endomyxa','?'),'Cercozoa':('Cercozoa','?'),'Colponemida':('colponemids','colponemids'),'Centroplasthelida':('Centroplasthelida','Centroplasthelida'),'Perkinsozoa':('Perkinsea','Perkinsea'),'Preaxostyla':('Oxymonadida','Oxymonadida'),'Malawimonada':('Malawimonadida','Malawimonadida'),'Ichthyosporea':('Ichthyosporea','?'),'Rotosphaerida':('Rotosphaerida','?'),'Filasterea':('Filasterea','?'),'Choanoflagellata':('Choanoflagellata','?'),'Tubulinea':('Tubulinea','?'),'Chlorophyta':('Chlorophyta','?'),'Prasinodermophyta':('Palmophyllophyceae','Prasinoderma-clade')}
for g in ('Xanthophyceae','Eustigmatophyceae','Pelagophyceae','Dictyochophyceae','Synchromophyceae','Schizocladiophyceae','Pinguiophyceae','Phaeothamniophyceae','Phaeosacciophyceae','Bolidophyceae'): G[g]=('Ochrophyta',g)
un=[];M=[]
for r in ours:
    if r['group'] in('Ascomycota','Basidiomycota','Chytridiomycota','Calcarisporiellomycota'): continue
    g=r['species'].replace('[','').split()[0]
    t=g2.get(g) or (o2[r['order']].most_common(1)[0][0] if r['order'] in o2 else None) or G.get(r['group'])
    if not t: un.append((r['group'],r['order'],r['species'],r['status'])); continue
    M.append((t[0],t[1],r['species'],r['status'],r['source']))
REDO={'Acrochaetiales':'Nemaliophycidae','Nemaliales':'Nemaliophycidae'}
norm=lambda s:__import__('re').sub(r'[^a-z0-9]','',s.lower().replace('sp.',''). replace('_sp_','_'))
names={norm(x['name']) for x in pool}|{norm('_'.join(x['name'].split('_')[:2])) for x in pool if '_sp' not in x['name']}
for r in un[:]:
    if r[0]=='Rhodophyta': M.append(('Eurhodophytina','Florideophyceae',r[2],r[3],'')); un.remove(r)
M=[m for m in M if norm(m[2]) not in names]
print('our protist/algal genomes',len(M),'unplaced',len(un)); print(un)
spec=lambda x:'_'.join(x['name'].split('_')[:3] if '_sp' in x['name'] else x['name'].split('_')[:2])
base=collections.defaultdict(set)
for x in pool:
    if x['t1'] not in('Metazoa','Fungi') and 'EST' not in x['type'] and x['genes']<=60000 and x['score']>=(.35 if x['type']=='genome' else .5): base[x['t1'],x['t2']].add(spec(x))
have=collections.defaultdict(set);need=collections.defaultdict(set)
for a,b,s,st_,src in M: (have if st_ in('ncbi_annotated','jgi_portal','tsa_transcriptome') else need)[a,b].add(s)
def roll(d,k): 
    o=collections.defaultdict(set)
    for key,v in d.items(): o[key[0] if k else key]|=v
    return o
allk={(x['t1'],x['t2']) for x in pool if x['t1'] not in('Metazoa','Fungi')}|set(have)|set(need)
for lev in(1,0):
    b,h,n=roll(base,lev),roll(have,lev),roll(need,lev); ks={k[0] for k in allk} if lev else {k for k in allk if k[1]!='?'}
    f=lambda k,*d:sum(len(x[k]) for x in d)
    for m in (4,8): print('LEVEL','lineage' if lev else 'subgroup',len(ks),'>=',m,': public',sum(f(k,b)>=m for k in ks),'+with proteins',sum(f(k,b,h)>=m for k in ks),'+predicted',sum(f(k,b,h,n)>=m for k in ks))
    print(' gains:'); 
    for k in sorted(ks,key=lambda k:f(k,b)):
        if f(k,b)<4 and f(k,h,n): print('  ',k,'public',f(k,b),'+have',f(k,h),'+need',f(k,n),sorted(h[k])[:3],sorted(n[k])[:4])
    if lev: print(' still short with no help:',[ (k,f(k,b)) for k in ks if f(k,b)<4 and not f(k,h,n)])
print('== by status'); print(collections.Counter(m[3] for m in M)); tot=collections.Counter(m[0] for m in M); print(tot.most_common(45))
