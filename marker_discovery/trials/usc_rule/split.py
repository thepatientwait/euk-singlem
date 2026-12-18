import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open(__file__.replace('split','evalr')).read())
for n in D:
    s=[x for x,f in F[n].items() if f['lo']>=.4 and f['single']>=.9 and f['over']<=.05]
    for lab,k in (('outsider from a species already in the group (paralog)','par'),('outsider from a species missing from the group (likely split ortholog)','mis')):
        v=[F[n][x][k] for x in s]; print(n,len(s),lab,'none',sum(a==0 for a in v),'<10%',sum(a<.1 for a in v),'<25%',sum(a<.25 for a in v),'>=50%',sum(a>=.5 for a in v))
    v=[F[n][x] for x in s]; print('  both <10%',sum(f['par']<.1 and f['mis']<.1 for f in v),' both<25%',sum(f['par']<.25 and f['mis']<.25 for f in v))
    # per kingdom who carries paralog risk
    t=collections.Counter();b=collections.Counter()
    for x in s:
        for sp,med,par,mis in D[n]['risk'][x]: t[D[n]['king'][sp]]+=1; b[D[n]['king'][sp]]+=par>med
    print('  members at paralog risk',{k:round(b[k]/t[k],2) for k in t})
