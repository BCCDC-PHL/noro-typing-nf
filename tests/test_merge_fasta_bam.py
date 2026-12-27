import random
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from merge_fasta_bam import make_merged_fasta, merge_sequences

HEADER = 'sample|GII.1-GII.P2|G-P|composite'


def genome(length, seed=1):
    return ''.join(random.Random(seed).choices('ACGT', k=length))


def diverge(seq, seed=2):
    """Change every tenth base."""
    rng = random.Random(seed)
    return ''.join(rng.choice('ACGT'.replace(b, '')) if i % 10 == 5 else b for i, b in enumerate(seq))


def depth(length, covered=(), reads=20):
    """Depth of `reads` over the covered (start, stop) span and zero elsewhere."""
    out = np.zeros(length)
    if covered:
        out[slice(*covered)] = reads
    return out


class TestMergeSequences(unittest.TestCase):

    def setUp(self):
        self.g = genome(600)
        self.p = diverge(self.g)

    def test_truncated_reference_does_not_duplicate_the_crossover(self):
        # The P-type record lacks the first 90 bases. The sample follows it up to 300, then the G-type.
        p = self.p[90:]
        merged = merge_sequences(self.g, p, depth(600, (300, 600)), depth(510, (0, 210)))
        self.assertEqual(merged, self.g[:90] + self.p[90:300] + self.g[300:])

    def test_truncated_gtype_reference_keeps_the_start_of_the_ptype(self):
        g = self.g[90:]
        merged = merge_sequences(g, self.p, depth(510, (210, 510)), depth(600, (0, 300)))
        self.assertEqual(merged, self.p[:300] + self.g[300:])

    def test_missing_3_prime_end_is_filled_from_the_other_reference(self):
        merged = merge_sequences(self.g[:550], self.p, depth(550, (300, 550)), depth(600, (0, 300)))
        self.assertEqual(merged, self.p[:300] + self.g[300:550] + self.p[550:])

    def test_insertion_follows_the_deeper_reference(self):
        g = self.g[:200] + genome(36, seed=3) + self.g[200:]
        self.assertEqual(merge_sequences(g, self.p, depth(636, (0, 636)), depth(600)), g)
        self.assertEqual(merge_sequences(g, self.p, depth(636), depth(600, (0, 600))), self.p)
        self.assertEqual(merge_sequences(self.p, g, depth(600), depth(636, (0, 636))), g)
        self.assertEqual(merge_sequences(self.p, g, depth(600, (0, 600)), depth(636)), self.p)

    def test_insertion_with_uneven_depth_is_not_split(self):
        g = self.g[:200] + genome(36, seed=3) + self.g[200:]
        g_depth = depth(636, (0, 636))
        g_depth[210:220] = 5
        self.assertEqual(merge_sequences(g, self.p, g_depth, depth(600, (0, 600), reads=10)), g)

    def test_ties_and_uncovered_positions_follow_the_first_reference(self):
        self.assertEqual(merge_sequences(self.g, self.p, depth(600), depth(600)), self.g)


class TestMergedFasta(unittest.TestCase):

    def merge(self, refs, reads):
        """Merge refs {name: seq} using perfect-match reads (ref_index, start, length)."""
        with tempfile.TemporaryDirectory() as tmp:
            fasta, bam = Path(tmp) / 'refs.fasta', str(Path(tmp) / 'reads.bam')
            fasta.write_text(''.join(f'>{name} {HEADER}\n{seq}\n' for name, seq in refs.items()))
            seqs = list(refs.values())
            header = {'HD': {'VN': '1.6'}, 'SQ': [{'SN': n, 'LN': len(s)} for n, s in refs.items()]}
            with pysam.AlignmentFile(bam + '.unsorted', 'wb', header=header) as out:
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
            pysam.sort('-o', bam, bam + '.unsorted')
            pysam.index(bam)
            return make_merged_fasta(bam, fasta)

    def test_read_depth_picks_the_reference(self):
        g = genome(300)
        p = diverge(g)[40:]
        merged = self.merge({'gtype': g, 'ptype': p}, [
            (1, 0, 110), (1, 0, 110),                # ptype: depth 2 over its first 110 bases
            (0, 100, 200),                           # gtype: depth 1 from 100 to the end
        ])
        self.assertEqual(str(merged.seq), g[:40] + p[:110] + g[150:])
        self.assertEqual(merged.id, HEADER)

    def test_single_reference_is_renamed(self):
        g = genome(300)
        merged = self.merge({'gtype': g}, [(0, 0, 100)])
        self.assertEqual((merged.id, str(merged.seq)), (HEADER, g))


if __name__ == '__main__':
    unittest.main()
