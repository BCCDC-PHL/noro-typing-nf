import sys
import tempfile
import unittest
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from merge_fasta_bam import make_merged_fasta

REF_LEN = 20


def write_bam(path, reads):
    """Write a sorted, indexed BAM of perfect matches. reads: (ref_index, start, length)."""
    header = {'HD': {'VN': '1.6'}, 'SQ': [{'SN': 'gtype', 'LN': REF_LEN}, {'SN': 'ptype', 'LN': REF_LEN}]}
    seqs = ['A' * REF_LEN, 'C' * REF_LEN]
    unsorted = str(path) + '.unsorted.bam'
    with pysam.AlignmentFile(unsorted, 'wb', header=header) as out:
        for n, (ref_id, start, length) in enumerate(reads):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f'read{n}'
            read.reference_id = ref_id
            read.reference_start = start
            read.cigartuples = [(0, length)]
            read.query_sequence = seqs[ref_id][start:start + length]
            read.query_qualities = pysam.qualitystring_to_array('I' * length)
            read.mapping_quality = 60
            out.write(read)
    pysam.sort('-o', str(path), unsorted)
    pysam.index(str(path))


class TestMergedReference(unittest.TestCase):

    def test_deeper_reference_wins_and_gaps_become_n(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fasta = tmp / 'refs.fasta'
            fasta.write_text(f'>gtype\n{"A" * REF_LEN}\n>ptype\n{"C" * REF_LEN}\n')
            bam = tmp / 'reads.bam'
            write_bam(bam, [
                (0, 0, 10), (0, 0, 10), (0, 0, 10),  # gtype: depth 3 over 0-9
                (1, 0, 13),                          # ptype: depth 1 over 0-12
                (1, 16, 4),                          # ptype: depth 1 over 16-19; 13-15 uncovered
            ])
            merged = make_merged_fasta(str(bam), str(fasta), 'merged')
        self.assertEqual(str(merged.seq), 'A' * 10 + 'C' * 3 + 'N' * 3 + 'C' * 4)


if __name__ == '__main__':
    unittest.main()
