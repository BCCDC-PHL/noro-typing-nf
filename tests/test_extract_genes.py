import sys
import unittest
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from extract_genes import extract_gene, init_aligner

UPSTREAM = 'TCAGTACGGATCCTTAGCAT'     # 20 nt, ref positions 1-20
GENE = 'ATGGCTGCAGCTGCAGCT'          # 18 nt, ref positions 21-38
DOWNSTREAM = 'CGTTAACGGTCATCAGTCGA'   # 20 nt


class TestGeneCoordinates(unittest.TestCase):

    def test_gene_found_through_upstream_deletion_and_gene_insertion(self):
        ref = SeqRecord(Seq(UPSTREAM + GENE + DOWNSTREAM), id='ref')
        # Query lacks 3 upstream bases and carries a 3-base insertion inside the gene
        gene_with_insertion = GENE[:9] + 'GGG' + GENE[9:]
        query = SeqRecord(Seq(UPSTREAM[:10] + UPSTREAM[13:] + gene_with_insertion + DOWNSTREAM), id='query')

        record, (start, end) = extract_gene(query, init_aligner(), ref, {'start': 21, 'end': 38}, debug=False)

        self.assertEqual(str(record.seq), gene_with_insertion)
        self.assertEqual((start, end), (17, 38))


if __name__ == '__main__':
    unittest.main()
