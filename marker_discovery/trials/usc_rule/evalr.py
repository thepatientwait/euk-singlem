import pickle,sys,os,statistics as st,collections
W=os.path.dirname(os.path.abspath(__file__)); D={n:pickle.load(open(f'{W}/n{n}.pkl','rb')) for n in (50,150) if os.path.exists(f'{W}/n{n}.pkl')}
KS=['Metazoa','Fungi','Viridiplantae','Protists']
F={}
for n,d in D.items():
    F[n]={}
    for x,c in d['copies'].items():
        o=len(c); pk=collections.Counter(d['king'][s] for s in c); p=[pk[k]/d['size'][k] for k in KS]
        r=d['risk'][x]
        F[n][x]=dict(occ=o/len(d['sp']),p=p,bal=sum(p)/4,lo=min(p),single=sum(v==1 for v in c.values())/o,mx=max(c.values()),over=sum(v>2 for v in c.values())/o,
            par=sum(a[2]>a[1] for a in r)/len(r),mis=sum(a[3]>a[1] for a in r)/len(r),maxpar=max(a[2] for a in r))
def old(f): return f['occ']>=.8 and f['single']>=.9 and f['mx']<=2
R={'A current: 80% overall, hard cap 2':old,
 'B A + soft cap 2%':lambda f:f['occ']>=.8 and f['single']>=.9 and f['over']<=.02,
}
for lo in (.4,.5,.6,.7): R[f'C >={lo:.0%} in every group, soft 2%']=lambda f,lo=lo:f['lo']>=lo and f['single']>=.9 and f['over']<=.02
for b in (.7,.75,.8): R[f'D balanced mean>={b:.0%}, each>=50%, soft 2%']=lambda f,b=b:f['bal']>=b and f['lo']>=.5 and f['single']>=.9 and f['over']<=.02
for c in (.0,.01,.05,1): R[f'E each>=50%, mean>=75%, over-cap<={c:.0%}']=lambda f,c=c:f['bal']>=.75 and f['lo']>=.5 and f['single']>=.9 and f['over']<=c
sel={n:{k:{x for x,f in F[n].items() if r(f)} for k,r in R.items()} for n in D}
def fate(k):
    a,b=D[50],D[150]; shared=set(a['sp'].values())&set(b['sp'].values()); out=0
    for x in sel[50][k]:
        c=collections.Counter(b['group_by_name'].get(g) for s,g in a['genes'][x] if s in shared)
        if c and c.most_common(1)[0][0] in sel[150][k]: out+=1
    return out
for n in D:
    print(f'== n{n}', dict(D[n]['size']))
    print('%-46s %5s | presence %s | paralog risk: none <10%% <25%% | missed-ortholog<10%% | max copies(median,max)'%('rule','n',' '.join(k[:5] for k in KS)))
    for k in R:
        s=[F[n][x] for x in sel[n][k]]
        if not s: print(k,0); continue
        print('%-46s %5d | %s | %4d %4d %4d | %4d | %g %d%s'%(k,len(s),' '.join('%.2f'%st.mean(f['p'][i] for f in s) for i in range(4)),sum(f['par']==0 for f in s),sum(f['par']<.1 for f in s),sum(f['par']<.25 for f in s),sum(f['mis']<.1 for f in s),st.median(f['mx'] for f in s),max(f['mx'] for f in s), f'  | n50 picks kept at n150 {fate(k)}/{len(sel[50][k])}' if n==150 else ''))
