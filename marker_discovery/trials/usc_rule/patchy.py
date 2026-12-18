from greedy import *
import re
d=load(150); n=150; sp=d['sp']; ix={s:i for i,s in enumerate(sp)}
t=open('/bucket/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n150/orthofinder/Results_discovery/Species_Tree/SpeciesTree_rooted.txt').read().strip()
clades=[];stack=[]
for tok in re.findall(r'\(|\)|[^(),;:]+(?=:)|:[^(),;]+|,',re.sub(r'\)[^:,();]+',')',t)):
    if tok=='(': stack.append(set())
    elif tok==')':
        c=stack.pop(); clades.append(c)
        if stack: stack[-1]|=c
    elif tok[0] not in ':,': stack[-1].add(ix[tok])
clades.sort(key=len); assert len(clades[-1])==n
def occ(g):     # share of the smallest clade holding >=80% of the marker's species that has the marker
    s=set(g['sp']); best=next(c for c in clades if len(c&s)>=.8*len(s)); return len(best&s)/len(best)
for g in d['g'].values(): g['occ']=occ(g)
def rep(lab,ch,cov,K):
    show(d,lab,ch,cov,K); small=[d['g'][x] for x,_,_ in ch if d['g'][x]['n']<15]
    if small: print('   markers in <15 species:',len(small),'| fill of their clade: median %.2f'%st.median(g['occ'] for g in small),'| patchy (<50%% filled): %d'%sum(g['occ']<.5 for g in small),'| spanning 2+ major groups:',sum(len({d['king'][s] for s in g['sp']})>1 for g in small))
for K in (50,100):
    rep(f'K={K} as is',*greedy(d,K,lam=.5),K)
    full=d['g']
    for o in (.5,.7):
        d['g']={x:g for x,g in full.items() if g['occ']>=o}; rep(f'K={K} clade filled >={o:.0%}',*greedy(d,K,lam=.5),K); 
        if K==100 and o==.5:
            ch,cov=greedy(d,K,lam=.5); ks=[[cov[i] for i in range(n) if d['king'][i]==k] for k in KS]; print('   mean cov',[round(st.mean(v)) for v in ks],' species <50:',sum(c<50 for c in cov), 'protists >=80:',sum(c>=80 for c in ks[3]),'/39', 'size bands >=75,15-75,<15:',[sum(a<=d['g'][x]['n']<b for x,_,_ in ch) for a,b in((75,999),(15,75),(0,15))])
            print('   smallest examples'); 
            for x,_,_ in [c for c in ch if d['g'][c[0]]['n']<15][:8]: print('    ',d['name'][x],[d['meta'][sp[s]]['name'] for s in d['g'][x]['sp']])
    d['g']=full
