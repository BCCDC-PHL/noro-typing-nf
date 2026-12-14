import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam

SCRIPT = Path(__file__).resolve().parents[1] / 'bin' / 'make_pileup.py'
REF = 'ACGTACGTAC'


class MakePileupTest(unittest.TestCase):

    def test_n_read_base_is_not_counted(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / 'ref.fa').write_text(f'>ref\n{REF}\n')
            pysam.faidx(str(tmp / 'ref.fa'))
            header = {'HD': {'VN': '1.6'}, 'SQ': [{'SN': 'ref', 'LN': len(REF)}]}
            with pysam.AlignmentFile(tmp / 'in.bam', 'wb', header=header) as out:
                for n, seq in enumerate([REF, 'NCGTACGTAC']):
                    read = pysam.AlignedSegment(out.header)
                    read.query_name = f'read{n}'
                    read.reference_id = 0
                    read.reference_start = 0
                    read.cigartuples = [(0, len(REF))]
                    read.query_sequence = seq
                    read.query_qualities = pysam.qualitystring_to_array('I' * len(REF))
                    read.mapping_quality = 60
                    out.write(read)
            pysam.index(str(tmp / 'in.bam'))
            run = subprocess.run([sys.executable, str(SCRIPT), str(tmp / 'ref.fa'), str(tmp / 'in.bam')],
                                 capture_output=True, text=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            first = run.stdout.splitlines()[1].split('\t')
            self.assertEqual(first[2], '1')  # depth counts the A, not the N


if __name__ == '__main__':
    unittest.main()
