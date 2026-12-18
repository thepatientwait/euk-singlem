import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open(__file__.replace('fate','evalr')).read())
a,b=D[50],D[150]; shared=set(a['sp'].values())&set(b['sp'].values()); bn=b['group_by_name']
allc=b['allcopies']; KN=[b['size'][k] for k in KS]
def feats(x):
    c=allc[x];o=len(c);pk=collections.Counter(b['king'][s] for s in c);p=[pk[k]/n for k,n in zip(KS,KN)]
    return dict(p=p,lo=min(p),single=sum(v==1 for v in c.values())/o,over=sum(v>2 for v in c.values())/o)
for k in ('A current: 80% overall, hard cap 2','C >=40% in every group, soft 2%','C >=50% in every group, soft 2%'):
    intact=[];why=collections.Counter();grp=collections.Counter();lost=0;tot=0
    for x in sel[50][k]:
        g=[(s,bn.get(n)) for s,n in a['genes'][x] if s in shared]
        t,nm=collections.Counter(q for _,q in g).most_common(1)[0]
        intact.append(nm/len(g)); 
        if t is None: why['largest part unassigned']+=1; continue
        f=feats(t)
        lo=.4 if '40%' in k else .5
        fails=[]
        if nm/len(g)<.7: fails.append('split apart')
        if f['lo']<lo: fails.append('presence'); grp[KS[f['p'].index(f['lo'])]]+=1
        if f['single']<.9: fails.append('single-copy<90%')
        if f['over']>.02: fails.append('cap')
        why['+'.join(fails) or 'kept']+=1
    print(k,'n50 picks',len(intact),'| share of genes staying together: median %.2f, <0.7: %d, <0.9: %d'%(st.median(intact),sum(i<.7 for i in intact),sum(i<.9 for i in intact)));print('  ',dict(why),'weakest group when presence fails',dict(grp))
# protists: presence in candidate groups per species, n150
for n in (50,150):
    d=D[n]; ks='C >=40% in every group, soft 2%'; s=sel[n][ks]
    r=sorted((sum(i in d['copies'][x] for x in s)/len(s),d['sp'][i]) for i in d['sp'] if d['king'][i]=='Protists'); print(n,'protist presence in C40 picks',[(q,round(p,2)) for p,q in r])
# with a paralog filter
print('rule + paralog risk (share of members at risk < 25%)')
for n in D:
  for k in ('A current: 80% overall, hard cap 2','B A + soft cap 2%','C >=40% in every group, soft 2%','C >=50% in every group, soft 2%'):
    for p in (.1,.25): 
        s=[F[n][x] for x in sel[n][k] if F[n][x]['par']<p]; print(n,k,'risk<',p,len(s),'presence',['%.2f'%st.mean(f['p'][i] for f in s) for i in range(4)])
# reciprocal: loose pool
for n in D: print(n,'C40 with over<=5%:',sum(f['lo']>=.4 and f['single']>=.9 and f['over']<=.05 for f in F[n].values()),'and single>=.85:',sum(f['lo']>=.4 and f['single']>=.85 and f['over']<=.05 for f in F[n].values()))
print('==== chosen rule')
ks='C40 5%'
r=lambda f:f['lo']>=.4 and f['single']>=.9 and f['over']<=.05
for n in D: sel[n][ks]={x for x,f in F[n].items() if r(f)}; s=[F[n][x] for x in sel[n][ks]]; print(n,len(s),['%.2f'%st.mean(f['p'][i] for f in s) for i in range(4)],'old rule groups also chosen',len(sel[n][ks]&sel[n]['A current: 80% overall, hard cap 2']),'max copies',max(f['mx'] for f in s),sum(f['mx']>5 for f in s))
print('n50 kept at n150',fate(ks),'of',len(sel[50][ks]))
