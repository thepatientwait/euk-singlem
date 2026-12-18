import csv,collections,statistics as st
W='/flash/SzollosiU/joshua-mitchell/tmp/euk_score/'
rd=lambda p,**k:list(csv.DictReader(open(p,**k),delimiter='\t'))
q=lambda s:(s or '').strip('"').strip("'")
E=rd('/flash/SzollosiU/joshua-mitchell/data/eukprot_v3/EukProt_included_data_sets.v03.2021_11_22.txt',encoding='latin-1')
hit=collections.defaultdict(set)
for l in open(W+'hits.tsv'):
    a,b,_=l.split('\t'); hit[a.split('|')[0]].add(b.split('|')[0])
cnt={l.split()[0]:int(l.split()[1]) for l in open(W+'counts.tsv')}
full=rd('discovery_species.tsv'); extra={r['id']:r for r in rd('extra_proteomes.tsv')}
HOST={'Metazoa','Fungi','Chlorophyta','Streptophyta','Palmophyllophyceae'}
# EukProt genus -> lineage for OrthoDB's protists; the rest by hand (None reported)
byg={}
for r in E: byg.setdefault(r['Name_to_Use'].split('_')[0],r); byg.setdefault(q(r['Genus_UniEuk']),r)
HAND={'Cryptophyta':'Guillardia','Cyclospora':'Toxoplasma','Moneuplotes':'Euplotes','Fragilaria':'Fragilariopsis','Stentor':'Blepharisma','Ochromonadaceae':'Ochromonas','Streblomastix':'Monocercomonoides','Parmales':'Triparma','Pavlovales':'Pavlova','Chrysophaeum':'Pelagomonas','Peronospora':'Phytophthora','Achlya':'Saprolegnia','Halteria':'Stylonychia','Histomonas':'Trichomonas','Hepatocystis':'Plasmodium','Nitzschia':'Fragilariopsis','Seminavis':'Phaeodactylum','Mayamaea':'Phaeodactylum','Fistulifera':'Phaeodactylum','Cyanidiococcus':'Cyanidioschyzon','Planoprotostelium':'Protostelium','Carpediemonas':'Giardia','Aduncisulcus':'Giardia','Anaeramoeba':'Anaeramoeba'}
pool=[]
for r in E:
    t1,t2=q(r['Taxogroup1_UniEuk']),q(r['Taxogroup2_UniEuk']); i=r['EukProt_ID']
    pool.append(dict(id=i,src='eukprot_v3',name=r['Name_to_Use'],sg=q(r['Supergroup_UniEuk']),t1=t1,t2=t2,path=[q(x) for x in r['Taxonomy_UniEuk'].split(';')],type=r['Data_Source_Type'],score=len(hit[i])/126,genes=cnt.get(i,0)))
odb=[r for r in full if r['source']=='orthodb_v12' and not r['kingdom']]; un=[]
for r in odb:
    g=r['name'].replace('[','').replace(']','').split()[0]; e=byg.get(g) or byg.get(HAND.get(g,''))
    if not e: un.append((r['group'],r['name'],r['id'])); continue
    pool.append(dict(id=r['id'],src='orthodb_v12',name=r['name'].replace(' ','_'),sg=q(e['Supergroup_UniEuk']),t1=q(e['Taxogroup1_UniEuk']),t2=q(e['Taxogroup2_UniEuk']),path=[q(x) for x in e['Taxonomy_UniEuk'].split(';')],type='genome',score=float(r['core_share']),genes=int(r['genes'])))
