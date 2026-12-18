import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open(__file__.replace('pieces','evalr')).read())
a,b=D[50],D[150]; shared=set(a['sp'].values())&set(b['sp'].values()); bn=b['group_by_name']; al=b['allcopies']
s50=[x for x,f in F[50].items() if f['lo']>=.4 and f['single']>=.9 and f['over']<=.05]
s150={x for x,f in F[150].items() if f['lo']>=.4 and f['single']>=.9 and f['over']<=.05}
def desc(x):
    c=al[x];k=collections.Counter(b['king'][s] for s in c);top,n=k.most_common(1)[0]
    return len(c),top,n/len(c),n/b['size'][top],sum(v==1 for v in c.values())/len(c)
kept=0;split=0;npieces=[];spec=collections.Counter();good=collections.Counter();tot=0;tiny=0;una=0;main=collections.Counter();ex=[];whole=0
for x in s50:
    g=[(s,bn.get(n)) for s,n in a['genes'][x] if s in shared]; c=collections.Counter(q for _,q in g); t,nm=c.most_common(1)[0]
    if t in s150: kept+=1; continue
    if nm/len(g)>=.9: whole+=1; continue
    split+=1; ps=[p for p in c if p]; una+=c[None]; npieces.append(len(ps)); ex.append((x,[(p,c[p])+tuple(round(v,2) if isinstance(v,float) else v for v in desc(p)) for p in ps]))
    for p in ps:
        n,top,pur,cov,sing=desc(p); tot+=1
        if n<5: tiny+=1; continue
        lab=('one group' if pur>=.9 else 'mixed'); spec[lab]+=1
        if pur>=.9:
            spec['  '+top]+=1
            if cov>=.7 and sing>=.9: good[top]+=1
print('n50 candidates',len(s50),'kept',kept,'failed but >=90% of genes together',whole,'failed and split',split)
print('pieces',tot,'median per group',st.median(npieces),'max',max(npieces),'| in <5 species',tiny,'| genes left unassigned',una); print('pieces in >=5 species:',dict(spec)); print('one-group pieces in >=70% of that group and single-copy in >=90%:',dict(good))
for e in ex[:8]: print(e)
# all of n150: groups that would be markers for one major group, whatever their history
w=collections.Counter(); 
for x,c in al.items():
    n,top,pur,cov,sing=desc(x)
    if pur>=.9 and cov>=.8 and sing>=.9 and sum(v>2 for v in c.values())<=.05*n: w[top]+=1
print('all n150 groups specific to one major group, in >=80% of it, single-copy:',dict(w))
