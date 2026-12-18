import sys; sys.path.insert(0,'/scratch/claude-12060/s/483267358327/scratchpad'); from pool import *
S={r['id']:r for r in csv.DictReader(open('/flash/SzollosiU/joshua-mitchell/tmp/screen/clean_score.tsv'),delimiter='\t')}
pool=[x for x in pool if x['id'] in S]
for x in pool: s=S[x['id']]; x['raw']=x['score']; x['score']=int(s['broad'])/126; x['multi']=float(s['multi']); x['foreign']=float(s['foreign_pct'])
QUOTA={'Metazoa':14,'Fungi':13,'Chlorophyta':5,'Streptophyta':5,'Palmophyllophyceae':2}
CAP=int(sys.argv[1]) if len(sys.argv)>1 else 45000
def ok(x,cap=None): return x['genes']<=(cap or CAP) and 'EST' not in x['type'] and x['score']>=(.35 if x['type']=='genome' else .5)
def key(x): return -(x['score']+.05*(x['type']=='genome')-.1*max(0,x['genes']-15000)/10000-.5*x['foreign']/100-.1*x['multi'])
def shared(x,out):
    n=0
    for y in out:
        k=0
        for a,b in zip(x['path'][:-1],y['path'][:-1]):
            if a!=b: break
            k+=1
        n=max(n,k-len(set(y['path'][:3])))
    return max(0,n)
genus=lambda x:x['name'].split('_')[0]; spec=lambda x:'_'.join(x['name'].split('_')[:3] if '_sp' in x['name'] else x['name'].split('_')[:2])
units=collections.defaultdict(list)
for x in pool: units[x['t1']].append(x)
order=sorted(units,key=lambda t:(t in HOST,len({spec(x) for x in units[t] if ok(x)}),t))
chosen=[];empty=[];short=[]
for t in order:
    c=sorted(filter(ok,units[t]),key=key) or sorted((x for x in units[t] if ok(x,60000)),key=key)
    if not c: empty.append((t,[(x['name'],round(x['score'],2)) for x in units[t]])); continue
    ng=len({genus(x) for x in c}); quota=QUOTA.get(t,6 if ng>=25 else 4)
    t2n=collections.Counter(x['t2'] for x in units[t]); used=collections.Counter(); out=[]; gs=set(); ss=set()
    if t=='Fungi':      # reduced, fast-evolving and otherwise lost: a set of relatives
        for x in [x for x in c if x['t2']=='Microsporidia'][:4]: out.append(x); used['Microsporidia']=9; gs.add(genus(x)); ss.add(spec(x))
    while len(out)<quota:
        rest=[x for x in c if spec(x) not in ss and x not in out]
        fresh=[x for x in rest if genus(x) not in gs] or rest
        if not fresh: break
        low=min(used[x['t2']] for x in fresh); 
        # with more subgroups than slots, the larger (better supported) subgroups go first
        tier=[y for y in fresh if used[y['t2']]==low]; big=max(t2n[y['t2']] for y in tier); x=min((y for y in tier if t2n[y['t2']]==big),key=lambda y:key(y)+.04*shared(y,out))
        out.append(x); used[x['t2']]+=1; gs.add(genus(x)); ss.add(spec(x))
    chosen+=out
    if len(out)<4: short.append((t,len(out)))
if __name__=='__main__':
    ex={**extra}; fr={r['id']:r for r in full}; rows=[]
    KING={'Metazoa':'Metazoa','Fungi':'Fungi','Chlorophyta':'Viridiplantae','Streptophyta':'Viridiplantae','Palmophyllophyceae':'Viridiplantae'}
    cols=['group_rank','group','kingdom','order','source','id','taxid','name','data_type','assembly','genes','core_share','our_genomes_in_group']
    with open('/flash/SzollosiU/joshua-mitchell/tmp/screen/protist_rich_v2.tsv','w',newline='') as h:
        w=csv.DictWriter(h,cols+['supergroup','broad_markers'],delimiter='\t'); w.writeheader()
        for x in chosen:
            b=fr.get(x['id']) or {}
            w.writerow({**{k:'' for k in cols},**{k:b.get(k,'') for k in ('order','assembly','core_share','our_genomes_in_group')},'group_rank':'lineage','group':x['t1'],'kingdom':KING.get(x['t1'],''),'source':x['src'],'id':x['id'],'taxid':b.get('taxid') or ex.get(x['id'],{}).get('taxid',''),'name':x['name'],'data_type':x['type'],'genes':x['genes'],'supergroup':x['sg'],'broad_markers':round(x['score'],2) if x['src']=='eukprot_v3' else ''})
    k=collections.Counter(KING.get(x['t1'],'Protists') for x in chosen); print(len(chosen),dict(k),'genes total',sum(x['genes'] for x in chosen),'max',max((x['genes'],x['name']) for x in chosen))
    print('types',collections.Counter((x['src'],x['type']) for x in chosen)); print('dup ids',len(chosen)-len({x['id'] for x in chosen}),'missing taxid',sum(not (fr.get(x['id'],{}).get('taxid') or ex.get(x['id'],{}).get('taxid')) for x in chosen))
    print('short (<4):',short); print('nothing usable:',empty); print('units with >=4:',sum(v>=4 for v in collections.Counter(x['t1'] for x in chosen).values()))
    n150={r['id'] for r in rd('species_scaling/n150.tsv')}; print('shared with n150',sum(x['id'] in n150 for x in chosen))
    print('total genes n150 (known)',sum(int(r['genes']) for r in rd('species_scaling/n150.tsv') if r['genes']),'+ eukprot',sum(cnt[r['id']] for r in rd('species_scaling/n150.tsv') if r['id'] in cnt))
    for t in order:
        v=[x for x in chosen if x['t1']==t]
        if v: print(f"{v[0]['sg']} / {t}: "+', '.join(f"{x['name']} {x['score']:.2f}{'g' if x['type']=='genome' else ''}" for x in v))
