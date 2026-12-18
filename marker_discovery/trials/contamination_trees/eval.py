import csv,collections
W='/flash/SzollosiU/joshua-mitchell/tmp/contam/'
D={r['dataset']:r['name'] for r in csv.DictReader(open(W+'datasets.tsv'),delimiter='\t')}
drop=set(l.strip() for l in open(W+'foreign_proteins.txt'))
pct={r['id']:float(r['foreign_pct']) for r in csv.DictReader(open('/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery/species_scaling/protist_rich_contamination.tsv'),delimiter='\t')}
FE={r['protein']:r for r in csv.DictReader(open(W+'feat.tsv'),delimiter='\t')}
V=list(csv.DictReader(open(W+'verdict.tsv'),delimiter='\t'))
ds=lambda r:r['protein'].split('|')[0]
own=collections.Counter(ds(r) for r in V)
def cl(r):
    f=FE.get(r['protein']); v=r['verdict']
    return 'own' if v=='own' else 'unres' if v=='unresolved' else 'source' if f and v==f['source'] else 'other foreign'
def show(n,rs):
    c=collections.Counter(map(cl,rs)); t=len(rs) or 1; print(f'{n:44} n={len(rs):5}',{k:f'{c[k]} ({100*c[k]/t:.0f}%)' for k in('source','other foreign','own','unres')})
fl=lambda r:r['protein'].split('|',1)[1] in drop
BAD={'EP00970','EP00490'}
show('flagged',[r for r in V if fl(r)]); show('flagged, not Alexandrium/Sorites',[r for r in V if fl(r) and ds(r) not in BAD])
show('not flagged, species <0.1% foreign',[r for r in V if not fl(r) and pct[ds(r)]<.1])
show('not flagged, species >=1%',[r for r in V if not fl(r) and pct[ds(r)]>=1 and ds(r) not in BAD])
print('-- by identity, all proteins whose best hit is foreign (excl. the two bad sets)')
X=[r for r in V if r['protein'] in FE and ds(r) not in BAD]
for rel in('has relatives','lone/none hit'):
    for a,b in((50,60),(60,65),(65,70),(70,75),(75,80),(80,85),(85,90),(90,95),(95,101)):
        show(f'{rel} {a}-{b}',[r for r in X if a<=float(FE[r["protein"]]['identity'])<b and (float(FE[r["protein"]]['own_bits'])>0)==(rel=='has relatives')])
print('-- score ratio, with relatives, id>=60')
for a,b in((1,1.05),(1.05,1.15),(1.15,1.3),(1.3,1.6),(1.6,99)):
    show(f'ratio {a}-{b}',[r for r in X if float(FE[r["protein"]]['own_bits'])>0 and float(FE[r["protein"]]['identity'])>=60 and a<=float(FE[r["protein"]]['bits'])/float(FE[r["protein"]]['own_bits'])<b])
print('-- species')
for s in sorted({ds(r) for r in V if fl(r)},key=lambda s:-pct[s])[:22]:
    show('F '+D[s],[r for r in V if ds(r)==s and fl(r)]); show('   rest',[r for r in V if ds(r)==s and not fl(r)])
