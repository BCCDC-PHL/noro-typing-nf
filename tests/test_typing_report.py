import sys
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from typing_report import merge_blast_dfs


def hits(prefix, rows):
    """rows: (sample, contig, type, composite)."""
    return pd.DataFrame(rows, columns=['sample_name', f'{prefix}_qseqid', f'{prefix}_type', f'{prefix}_composite'])


class MergeBlastDfsTest(unittest.TestCase):

    def test_every_sample_has_a_full_call(self):
        # s1 has an extra capsid-only hit on another contig, which used to break the partial merge
        g = hits('g', [('s1', 'A', 'GII.4', 3.0), ('s1', 'B', 'GII.2', 1.0), ('s2', 'C', 'GII.17', 3.0)])
        p = hits('p', [('s1', 'A', 'GII.P16', 3.0), ('s2', 'C', 'GII.P17', 3.0)])
        out = merge_blast_dfs(g, p)
        self.assertEqual(sorted(out['combined_type']), ['GII.17_GII.P17', 'GII.4_GII.P16'])

    def test_sample_without_a_full_call_gets_best_hits(self):
        g = hits('g', [('s1', 'A', 'GII.4', 3.0), ('s2', 'C', 'GII.17', 3.0)])
        p = hits('p', [('s1', 'A', 'GII.P16', 3.0), ('s2', 'D', 'GII.P17', 2.0)])
        out = merge_blast_dfs(g, p).set_index('sample_name')
        self.assertEqual(out.loc['s1', 'combined_type'], 'GII.4_GII.P16')
        self.assertEqual(out.loc['s2', 'combined_type'], 'GII.17_GII.P17')
        self.assertEqual(out.loc['s2', 'qseqid'], 'C__D')


if __name__ == '__main__':
    unittest.main()
