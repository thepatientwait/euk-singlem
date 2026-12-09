"""Grouping and picking of discovery species."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))

from discovery_lib import eukprot_candidates, group_of, lineage, pick_group


# a toy taxonomy: Eukaryota (2759) > phylum P > classes C1, C2 > orders O1, O2, O3 > species; and an unranked clade X
PARENT = {'2759': '1', 'P': '2759', 'C1': 'P', 'C2': 'P', 'O1': 'C1', 'O2': 'C1', 'O3': 'C2',
          's1': 'O1', 's2': 'O1', 's3': 'O2', 's4': 'O3', 'X': '2759', 'Y': 'X', 's5': 'Y'}
RANK   = {'2759': 'superkingdom', 'P': 'phylum', 'C1': 'class', 'C2': 'class', 'O1': 'order', 'O2': 'order',
          'O3': 'order', 's1': 'species', 's2': 'species', 's3': 'species', 's4': 'species', 'X': 'clade',
          'Y': 'clade', 's5': 'species'}


def member(taxid, score):
    return dict(taxid=taxid, sort_key=(0, -score), lin=lineage(taxid, PARENT, RANK, {}))


class TestDiscoveryLib(unittest.TestCase):
    def test_group_of(self):
        self.assertEqual(group_of(lineage('s1', PARENT, RANK, {})), ('order', 'O1'))
        # no order, class or phylum: the node directly below Eukaryota
        self.assertEqual(group_of(lineage('s5', PARENT, RANK, {})), ('clade', 'X'))

    def test_spreads_over_families_then_genera(self):
        # f1: s1, s2 (genus g1), s3 (g2); f2: s4. s1 and s2 score best, but the second pick must be the other family
        members = []
        for taxid, score, family, genus in (('s1', 10, 'f1', 'g1'), ('s2', 9, 'f1', 'g1'), ('s3', 5, 'f1', 'g2'), ('s4', 1, 'f2', 'g3')):
            m = member(taxid, score)
            m['lin'].update(family=family, genus=genus)
            members.append(m)
        picked = [m['taxid'] for m in pick_group(members, min_per=2, max_per=5)]
        self.assertEqual(picked, ['s1', 's4'])      # 2 families -> 2 species
        picked = [m['taxid'] for m in pick_group(members, min_per=3, max_per=5)]
        self.assertEqual(picked, ['s1', 's4', 's3'])  # third: unused genus before the better s2

    def test_one_per_species(self):
        members = [member('s1', 10), member('s1', 9)]
        self.assertEqual(len(pick_group(members, min_per=2, max_per=5)), 1)

    def test_eukprot_set_without_species_or_genus_goes_to_its_clade(self):
        columns = ['Name_to_Use', 'Genus_UniEuk', 'Taxogroup2_UniEuk', 'Taxogroup1_UniEuk', 'Supergroup_UniEuk',
                   'EukProt_ID', 'Data_Source_Type']
        rows    = [['Known_sp', 'Known', 'N/A', 'N/A', 'N/A', 'EP1', 'genome'],                  # species in OrthoDB: left out
                   ['Yy_sp_strain', 'N/A', 'N/A', 'N/A', 'N/A', 'EP2', 'transcriptome'],         # first word of the name is a clade
                   ['Zz_sp_strain', 'N/A', 'N/A', 'X', 'N/A', 'EP3', 'transcriptome'],           # a taxogroup is
                   ['Ww_sp_strain', 'N/A', 'N/A', 'N/A', 'N/A', 'EP4', 'transcriptome']]         # nothing NCBI knows
        taxonomy = (PARENT, RANK, {}, {'Known': ['s1'], 'Yy': ['Y'], 'X': ['X']}, {})
        with tempfile.NamedTemporaryFile('w', suffix='.tsv', newline='') as table:
            writer = csv.writer(table, delimiter='\t')
            writer.writerow(columns)
            writer.writerows(rows)
            table.flush()
            found = {c['id']: c['taxid'] for c in eukprot_candidates(table.name, taxonomy, {'s1'})}
        self.assertEqual(found, {'EP2': 'Y', 'EP3': 'X'})


if __name__ == '__main__':
    unittest.main()
