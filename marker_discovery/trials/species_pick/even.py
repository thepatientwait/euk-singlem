import sys; sys.argv=['x']; sys.path.insert(0,'/scratch/claude-12060/s/483267358327/scratchpad')
from pool import *
def big(sg,t1):
    if t1 in('Metazoa','Fungi'): return t1
    if sg=='Chloroplastida': return 'Plants+green algae'
    if sg=='Opisthokonta': return 'Other opisthokonts'
    if sg in('Rhodophyta','Glaucophyta','Rhodelphidia'): return 'Red algae+glaucophytes'
    if sg in('Haptophyta','Centroplasthelida','Cryptophyceae','Palpitomonas','Kathablepharidacea'): return 'Hapto/crypto/centrohelids'
    if sg in('Euglenozoa','Heterolobosea','Jakobida','Tsukubamonadida'): return 'Discobids'
    if sg in('Fornicata','Parabasalia','Preaxostyla','Anaeramoebidae','Barthelona'): return 'Metamonads'
    if sg in('Stramenopiles','Alveolata','Rhizaria','Amoebozoa'): return sg
    return 'Isolated lineages'
B={x['id']:big(x['sg'],x['t1']) for x in pool}
K={'Metazoa':'Metazoa','Fungi':'Fungi','Viridiplantae':'Plants+green algae'}
def c(p): return collections.Counter(K.get(r['kingdom']) or B.get(r['id'],'?') for r in rd(p))
a,b,f=c('species_scaling/n150.tsv'),c('species_scaling/protist_rich.tsv'),c('discovery_species.tsv')
# distinct usable species, proteome <=60k
u=collections.defaultdict(set)
for x in pool:
    if 'EST' not in x['type'] and x['genes']<=60000 and x['score']>=(.35 if x['type']=='genome' else .5):
        u[B[x['id']]].add('_'.join(x['name'].split('_')[:3] if '_sp' in x['name'] else x['name'].split('_')[:2]))
print('group | n150 | new | full list | usable in EukProt+list')
for g in sorted(f,key=lambda g:-f[g]): print(g,'|',a[g],'|',b[g],'|',f[g],'|',len(u[g]))
print(sum(a.values()),sum(b.values()),sum(f.values()))
