import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open(__file__.replace('limits','patchy')).read())
G=d['g']; n=150
ch,cov=None,None
def pool(f): return {x:g for x,g in G.items() if f(g)}
def run(lab,f,mn=4,K=100):
    s=d['g']; d['g']=pool(f); ch,cov=greedy(d,K,lam=.5,maxpar=1.01,min_need=mn); d['g']=s
    p=[cov[i] for i in range(n) if d['king'][i]=='Protists']; print('%-44s markers %4d protist median %3d | protists <50: %2d >=80: %2d | animals %d fungi %d | all species<50 %d'%(lab,len(ch),st.median(p),sum(c<50 for c in p),sum(c>=80 for c in p),st.median(cov[i] for i in range(n) if d['king'][i]=='Metazoa'),st.median(cov[i] for i in range(n) if d['king'][i]=='Fungi'),sum(c<50 for c in cov))); return cov
base=run('chosen settings',lambda g:g['par']<.25 and g['occ']>=.5)
run('clade fill 0.4',lambda g:g['par']<.25 and g['occ']>=.4)
run('clade fill 0.3',lambda g:g['par']<.25 and g['occ']>=.3)
run('paralog risk <40%',lambda g:g['par']<.4 and g['occ']>=.5)
run('risk <40%, fill 0.4',lambda g:g['par']<.4 and g['occ']>=.4)
run('>=3 needing species',lambda g:g['par']<.25 and g['occ']>=.5,mn=3)
run('>=2 needing species',lambda g:g['par']<.25 and g['occ']>=.5,mn=2)
print('\nspecies | type | markers | groups: usable, +risk, +fill | nearest species dist')
for i in sorted(range(n),key=lambda i:base[i])[:24]:
    g=[x for x in G.values() if i in x['sp']]; nd=min((d['dist'][sp[i],b],b) for b in sp if b!=sp[i])
    print(d['meta'][sp[i]]['name'],'|',d['meta'][sp[i]]['data_type'],'|',base[i],'|',len(g),sum(x['par']<.25 for x in g),sum(x['par']<.25 and x['occ']>=.5 for x in g),'| %.2f'%nd[0],d['meta'][nd[1]]['name'])
