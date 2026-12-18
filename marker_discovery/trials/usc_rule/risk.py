"""Per-member risk for every loosely eligible group: python risk.py N THREADS OUT.pkl"""
import sys,csv,re,collections,subprocess,tempfile,os,pickle
sys.path.insert(0,'/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery/scripts')
from homology_lib import orthofinder_groups, species_of
n,T,OUT=int(sys.argv[1]),sys.argv[2],sys.argv[3]
MD='/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery'
R=f'/bucket/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_n{n}/orthofinder/Results_discovery'; W=R+'/WorkingDirectory'
safe=lambda s: re.sub(r'[^\w.\-]','_',s)
meta={r['id']:r for r in csv.DictReader(open(f'{MD}/species_scaling/n{n}.tsv'),delimiter='\t')}
sp={}
for l in open(W+'/SpeciesIDs.txt'):
    i,f=l.strip().split(': '); sp[i]=f.rsplit('.',1)[0]
internal={}
for l in open(W+'/SequenceIDs.txt'):
    i,nm=l.rstrip('\n').split(': ',1); internal[safe(nm.split()[0])]=i.replace('_',':',1)
with open(R+'/Orthogroups/Orthogroups.tsv') as h: named=orthofinder_groups(h)
group_of={internal[safe(g)]:x for g,x in named.items()}
king={i:(meta[s]['kingdom'] or 'Protists') for i,s in sp.items()}; size=collections.Counter(king.values())
members=collections.defaultdict(list)
for g,x in group_of.items(): members[x].append(g)
copies={x:collections.Counter(species_of(g) for g in gs) for x,gs in members.items()}
cand=set()
for x,c in copies.items():
    if len(c)>=.5*len(sp) and sum(v==1 for v in c.values())>=.8*len(c): cand.add(x)
print(n,'candidates',len(cand),dict(size),flush=True)
members={x:members[x] for x in cand}
hits=collections.defaultdict(dict)
with tempfile.TemporaryDirectory() as tmp:
    open(tmp+'/ids','w').writelines(g.replace(':','_',1)+'\n' for gs in members.values() for g in gs)
    open(tmp+'/f.awk','w').write('BEGIN {FS = OFS = "\\t"} NR == FNR {s[$1]; next} ($1 in s) || ($2 in s) {print $1, $2, $12}\n')
    subprocess.run(f'ls {W} | grep -E "^Blast[0-9]+_[0-9]+\\.txt\\.gz$" | xargs -P {T} -I@ sh -c "zcat {W}/@ | awk -f {tmp}/f.awk {tmp}/ids - > {tmp}/@.tsv"',shell=True,check=True)
    for e in os.scandir(tmp):
        if not e.name.endswith('.gz.tsv'): continue
        for l in open(e.path):
            q,t,b=l.rstrip('\n').split('\t'); q=q.replace('_',':',1);t=t.replace('_',':',1);b=float(b)
            for a,o in((q,t),(t,q)):
                if group_of.get(a) in cand and b>hits[a].get(o,0): hits[a][o]=b
res={}
for x,gs in members.items():
    rows=[]
    for g in gs:
        own=hits[g].get(g) or max(hits[g].values(),default=1)
        orth=sorted(hits[g].get(o,0)/own for o in gs if species_of(o)!=species_of(g)); med=orth[len(orth)//2]
        par=mis=0
        for o,b in hits[g].items():
            if group_of.get(o)!=x:
                if species_of(o) in copies[x]: par=max(par,b/own)
                else: mis=max(mis,b/own)
        rows.append((species_of(g),med,par,mis))
    res[x]=rows
names={x:[(sp[species_of(g)],g) for g in gs] for x,gs in members.items()}
inv={v:k for k,v in internal.items()}
pickle.dump(dict(sp=sp,king=king,size=size,copies={x:copies[x] for x in cand},allcopies=copies,risk=res,genes={x:[(sp[species_of(g)],inv[g]) for g in gs] for x,gs in members.items()},group_by_name={inv[g]:x for g,x in group_of.items()}),open(OUT,'wb'))
print('done',n,flush=True)
