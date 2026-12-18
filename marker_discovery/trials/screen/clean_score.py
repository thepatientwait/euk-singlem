# per candidate: broad markers (of 126) left after removing foreign proteins, share of those with > 1 copy, foreign %
import gzip,csv,collections
X='/flash/SzollosiU/joshua-mitchell/tmp/screen/'
f=set(gzip.open(X+'contamination/foreign_proteins.txt.gz','rt').read().split())
pct={r['id']:float(r['foreign_pct']) for r in csv.DictReader(open(X+'contamination/summary.tsv'),delimiter='\t')}
c=collections.defaultdict(collections.Counter)
for l in open(X+'broad_hits.tsv'):
    q,s,_=l.split('\t'); d,p=q.split('|',1)
    if p not in f: c[d][s.split('|')[0]]+=1
with open(X+'clean_score.tsv','w') as h:
    h.write('id\tbroad\tmulti\tforeign_pct\n')
    for d in pct: h.write(f"{d}\t{len(c[d])}\t{sum(v>1 for v in c[d].values())/max(len(c[d]),1):.3f}\t{pct[d]}\n")
