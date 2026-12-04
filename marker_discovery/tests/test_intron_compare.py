import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / 'scripts'))
from intron_compare import compare, read_models

# miniprot: two introns (gaps 200 and 300); MetaEuk: one matching intron (shifted 3 bp), a gene that stops before the second
MINIPROT = (
    'c1\tminiprot\tmRNA\t100\t1500\t.\t+\t.\tID=MP1;Target=1at2759_x 1 400\n'
    'c1\tminiprot\tCDS\t100\t300\t.\t+\t0\tParent=MP1;Target=1at2759_x 1 60\n'
    'c1\tminiprot\tCDS\t501\t800\t.\t+\t0\tParent=MP1;Target=1at2759_x 61 150\n'
    'c1\tminiprot\tCDS\t1101\t1500\t.\t+\t0\tParent=MP1;Target=1at2759_x 151 280\n'
)
METAEUK = (
    'c1\tMetaEuk\tmRNA\t100\t800\t.\t+\t.\tTarget_ID=1at2759_x;TCS_ID=T|c1|+|99_mRNA;Parent=T|c1|+|99\n'
    'c1\tMetaEuk\texon\t100\t303\t.\t+\t.\tTCS_ID=T|c1|+|99_exon_0;Parent=T|c1|+|99_mRNA\n'
    'c1\tMetaEuk\tCDS\t100\t303\t.\t+\t0\tTCS_ID=T|c1|+|99_CDS_0;Parent=T|c1|+|99_exon_0\n'
    'c1\tMetaEuk\tCDS\t501\t800\t.\t+\t0\tTCS_ID=T|c1|+|99_CDS_1;Parent=T|c1|+|99_exon_1\n'
)


def read(text):
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / 'x.gff'
        path.write_text(text)
        return read_models(path)


class TestIntronCompare(unittest.TestCase):
    def test_classes(self):
        self.assertEqual(dict(compare(read(MINIPROT), read(METAEUK))), {'matched': 1, 'outside': 1, 'metaeuk_only': 0})


if __name__ == '__main__':
    unittest.main()
