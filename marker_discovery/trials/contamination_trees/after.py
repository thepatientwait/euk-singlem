import csv,collections
W='/flash/SzollosiU/joshua-mitchell/tmp/contam/'; E='/flash/SzollosiU/joshua-mitchell/tmp/euk_score/'
D={r['dataset']:r for r in csv.DictReader(open(W+'datasets.tsv'),delimiter='\t')}
SPLIT={'Metazoa','Fungi','Ochrophyta','Dinoflagellata','Ciliophora','Apicomplexa'}
K={d:(r['group'] if r['group'] in SPLIT else r['supergroup']) for d,r in D.items()}
F=list(csv.DictReader(open(W+'flags.tsv'),delimiter='\t'))
fr=collections.Counter()      # (dataset, source group) foreign proteins
for r in F:
    if r['class']=='foreign': fr[r['protein'].split('|')[0],r['source']]+=1
drop=collections.defaultdict(set); kept=collections.Counter()
for r in F:
    s=r['protein'].split('|')[0]
    if r['class']=='foreign': drop[s].add(r['protein'])
    elif r['class']=='single' and float(r['identity'])>=95:
        # the other dataset is known to hold proteins of this one's group: the gene is ours
        if fr[r['source_dataset'],K[s]]>=20 and fr[r['source_dataset'],K[s]]>2*fr[s,r['source']]: kept[s]+=1
        else: drop[s].add(r['protein'])
idx={};n=collections.Counter()
for i in range(8):
    for l in open(f'{W}query{i}.faa'):
        if l[0]=='>': q=l[1:].strip(); s=q.split('|')[0]; n[s]+=1; idx[s,n[s]]=q
m=collections.defaultdict(lambda:collections.defaultdict(set))
for l in open(E+'hits.tsv'):
    a,b,_=l.split('\t'); s,k=a.split('|')
    if (s,int(k)) in idx: m[s][b.split('|')[0]].add(idx[s,int(k)])
cnt={l.split()[0]:int(l.split()[1]) for l in open(E+'counts.tsv')}
print('order check',[s for s in n if s in cnt and cnt[s]!=n[s]][:5])
out=[]
for s in n:
    b=len(m[s]); a=sum(bool(v-drop[s]) for v in m[s].values()); t=sum(bool(v&drop[s]) for v in m[s].values())
    out.append((100*len(drop[s])/n[s],D[s]['name'],K[s],n[s],len(drop[s]),kept[s],b,t,a))
out.sort(reverse=True)
print('total dropped',sum(x[4] for x in out),'of',sum(x[3] for x in out),'| species with >=1%:',sum(x[0]>=1 for x in out),'>=5%:',sum(x[0]>=5 for x in out),'>=10%',sum(x[0]>=10 for x in out))
print('pct name group proteins drop kept_single broad_before broad_with_foreign broad_after (of 126)')
for x in out[:34]: print(round(x[0],1),*x[1:])
print('most broad markers with a foreign copy'); 
for x in sorted(out,key=lambda x:-x[7])[:14]: print(*x[1:])
for s in ('EP00760','EP00742','EP00744','EP00743','EP00685'):
    print(D[s]['name'],{k:v for (d,k),v in fr.items() if d==s and v>10})
print('foreign euglenozoan proteins by dataset',[(D[d]['name'],v) for (d,k),v in fr.most_common() if k=='Euglenozoa'][:8])
S={r['id']:r for r in csv.DictReader(open(W+'summary.tsv'),delimiter='\t')}; ids={D[s]['name']:s for s in n}
with open('species_scaling/protist_rich_contamination.tsv','w') as f:
    f.write('id\tname\tproteins\tforeign\tforeign_pct\tmain_sources\tmain_datasets\tbroad_markers_after\n')
    for x in out: r=S[ids[x[1]]]; f.write('\t'.join(map(str,[r['id'],x[1],x[3],x[4],round(x[0],2),r['sources'],r['top_datasets'],x[8] if r['id'] in cnt else '']))+'\n')
with open(W+'foreign_proteins.txt','w') as f: f.writelines(p.split('|',1)[1]+'\n' for s in sorted(drop) for p in sorted(drop[s]))
