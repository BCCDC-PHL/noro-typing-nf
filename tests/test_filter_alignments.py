import sys
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from filter_alignments import filter_alignments


class TestCompositeScore(unittest.TestCase):

    def test_balanced_hit_beats_highest_bitscore(self):
        hits = pd.DataFrame({
            'qseqid':       ['contig1', 'contig1', 'contig1'],
            'sseqid':       ['long_divergent', 'balanced', 'short_identical'],
            'bitscore':     [1000, 900, 100],
            'pident':       [80.0, 99.0, 100.0],
            'prop_covered': [1.0, 0.95, 0.1],
        })
        best = filter_alignments(hits, ['bitscore', 'pident', 'prop_covered'], top_n_hits=1)
        self.assertEqual(best['sseqid'].tolist(), ['balanced'])

    def test_one_hit_per_contig_ranked_by_score(self):
        hits = pd.DataFrame({
            'qseqid':       ['c1', 'c1', 'c2'],
            'sseqid':       ['a', 'b', 'c'],
            'bitscore':     [500, 100, 300],
            'pident':       [99.0, 90.0, 95.0],
            'prop_covered': [0.9, 0.2, 0.5],
        })
        best = filter_alignments(hits, ['bitscore', 'pident', 'prop_covered'], top_n_hits=5)
        self.assertEqual(best['qseqid'].tolist(), ['c1', 'c2'])
        self.assertEqual(best['sseqid'].tolist(), ['a', 'c'])


if __name__ == '__main__':
    unittest.main()
