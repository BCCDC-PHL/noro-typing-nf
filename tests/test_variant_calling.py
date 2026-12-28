import random
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import pysam

REPO = Path(__file__).resolve().parents[1]
TOOLS = ['nextflow', 'freebayes', 'bcftools', 'samtools', 'bedtools']
REF_LEN = 900
READ_LEN = 150


def divergent_pair(spacing):
    """Return a random reference and a copy with one substitution every `spacing` bases."""
    rng = random.Random(1)
    ref = [rng.choice('ACGT') for _ in range(REF_LEN)]
    source = ref.copy()
    for i in range(spacing // 2, REF_LEN, spacing):
        source[i] = rng.choice([b for b in 'ACGT' if b != ref[i]])
    return ''.join(ref), ''.join(source)


def write_bam(path, source):
    """Write a sorted, indexed BAM of error-free reads from `source`, 30x away from the ends."""
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'ref', 'LN': REF_LEN}]}
    with pysam.AlignmentFile(str(path), 'wb', header=header) as out:
        for n, start in enumerate(range(0, REF_LEN - READ_LEN + 1, 5)):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f'read{n}'
            read.flag = 16 * (n % 2)
            read.reference_id = 0
            read.reference_start = start
            read.cigartuples = [(0, READ_LEN)]
            read.query_sequence = source[start:start + READ_LEN]
            read.query_qualities = pysam.qualitystring_to_array('I' * READ_LEN)
            read.mapping_quality = 60
            out.write(read)
    pysam.index(str(path))


@unittest.skipUnless(all(map(shutil.which, TOOLS)), f'needs {", ".join(TOOLS)} on PATH')
class TestDivergentReference(unittest.TestCase):

    def test_consensus_follows_reads_that_differ_from_the_reference(self):
        # One substitution every 8 bases puts 18 or 19 mismatches in every read.
        ref, source = divergent_pair(spacing=8)
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp).resolve()
            (tmp / 'ref.fasta').write_text(f'>ref\n{ref}\n')
            write_bam(tmp / 'reads.bam', source)
            run = subprocess.run(
                ['nextflow', 'run', REPO / 'tests/variant_calling.nf', '-c', REPO / 'nextflow.config',
                 '--bam', tmp / 'reads.bam', '--reference', tmp / 'ref.fasta', '--outdir', tmp / 'results'],
                cwd=tmp, capture_output=True, text=True)
            self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
            consensus = next((tmp / 'results').rglob('*consensus.fasta')).read_text().split('\n', 1)[1].replace('\n', '')
        covered = slice(READ_LEN, REF_LEN - READ_LEN)
        self.assertEqual(consensus[covered], source[covered])


if __name__ == '__main__':
    unittest.main()
