# writes datasets.tsv: dataset, name, supergroup, group (t1), genus, role (ref/query)
import csv,gzip,random
exec(open('/scratch/claude-12060/s/483267358327/scratchpad/pool.py').read())
W2='/flash/SzollosiU/joshua-mitchell/tmp/contam/'
sel=rd('species_scaling/protist_rich.tsv'); P={p['id']:p for p in pool}
Q={r['id'] for r in sel}
print('selected not in pool:',[ (r['id'],r['name']) for r in sel if r['id'] not in P])
rows=[(i,p['name'],p['sg'],p['t1'],p['name'].split('_')[0],'query' if i in Q else 'ref') for i,p in P.items()]
# one prokaryote organism per genus, fixed seed
lev={}
for l in gzip.open('/flash/SzollosiU/joshua-mitchell/data/orthodb_v12/odb12v2_level2species.tab.gz','rt'):
    a=l.rstrip().split('\t'); lev[a[1]]=a[3].strip('{}').split(',')[0]
dom={'2':'Bacteria','2157':'Archaea'}; by={}
for l in gzip.open('/flash/SzollosiU/joshua-mitchell/data/orthodb_v12/odb12v2_species.tab.gz','rt'):
    a=l.rstrip('\n').split('\t'); d=dom.get(lev.get(a[1]))
    if d: by.setdefault((d,a[2].replace('Candidatus ','').split()[0]),[]).append((a[1],a[2]))
for (d,g),v in sorted(by.items()):
    i,n=v[0]; rows.append((i,n.replace(' ','_'),d,d,g,'ref'))
print(len(by),'prokaryote genera;',len(rows),'datasets;',sum(r[5]=='query' for r in rows),'queries')
with open(W2+'datasets.tsv','w') as h:
    h.write('dataset\tname\tsupergroup\tgroup\tgenus\trole\n'); h.writelines('\t'.join(r)+'\n' for r in rows)
