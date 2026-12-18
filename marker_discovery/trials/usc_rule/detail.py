from greedy import *
d=load(150); n=150; sp=d['sp']
for K in (50,100):
    ch,cov=greedy(d,K,lam=.5); print(f'\nK={K}: species under target'); print([(d["meta"][sp[i]]["name"],d["meta"][sp[i]]["data_type"],cov[i]) for i in sorted(range(n),key=lambda i:cov[i]) if cov[i]<.8*K])
    step=max(1,len(ch)//8)
    for k in range(0,len(ch),step):
        part=ch[k:k+step]; print('  picks',k+1,'-',k+len(part),'median species per marker',st.median(d['g'][x]['n'] for x,_,_ in part),'share protists %.2f'%st.mean(sum(d['king'][s]=='Protists' for s in d['g'][x]['sp'])/len(d['g'][x]['sp']) for x,_,_ in part))
    mix=collections.Counter()
    for x,_,_ in ch:
        c=collections.Counter(d['king'][s] for s in d['g'][x]['sp']); mix['all 4 major groups' if len(c)==4 else '2-3 major groups' if len(c)>1 else 'only '+next(iter(c))]+=1
    print('  ',dict(mix))
