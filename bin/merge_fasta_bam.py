#!/usr/bin/env python3
"""Merge the best G-type and P-type references into one, following the deeper of the two along their alignment."""
import argparse
import sys

import numpy as np
import pysam
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from lib.tools import init_aligner


def get_args():
	parser = argparse.ArgumentParser()
	parser.add_argument('bam_file', help='BAM file of reads mapped competitively to the references')
	parser.add_argument('ref_fasta', help='One or two references in FASTA format')
	parser.add_argument('--outfasta', required=True, help='FASTA of the new merged reference sequence.')
	return parser.parse_args()


def read_depths(bampath):
	"""Return {reference name: number of reads aligned at each position}."""
	with pysam.AlignmentFile(bampath, 'rb') as bam:
		depths = {name: np.zeros(length) for name, length in zip(bam.references, bam.lengths)}
		for column in bam.pileup():
			depths[column.reference_name][column.reference_pos] = column.get_num_aligned()
	return depths


def merge_sequences(seq_a, seq_b, depth_a, depth_b):
	"""
	Align two references and return one sequence that takes each aligned position from the deeper one.
	Ties, including positions without reads, follow seq_a.
	"""
	# A stiff gap penalty keeps divergent stretches in one block instead of scattering short gaps
	alignment = init_aligner(open_gap=-5, x_gap=-0.5).align(seq_a, seq_b)[0]
	coords = alignment.coordinates.T
	merged = []

	for (a1, b1), (a2, b2) in zip(coords, coords[1:]):
		if a1 < a2 and b1 < b2:
			use_b = depth_b[b1:b2] > depth_a[a1:a2]
			merged += [b if use else a for a, b, use in zip(seq_a[a1:a2], seq_b[b1:b2], use_b)]
			continue

		# One reference has extra sequence here. Keep or drop all of it, so an indel is never split.
		terminal = a1 == b1 == 0 or (a2, b2) == (len(seq_a), len(seq_b))
		if a1 < a2:
			if terminal or depth_a[a1:a2].mean() >= depth_b[b1-1:b1+1].mean():
				merged += seq_a[a1:a2]
		elif terminal or depth_b[b1:b2].mean() > depth_a[a1-1:a1+1].mean():
			merged += seq_b[b1:b2]

	return ''.join(merged)


def make_merged_fasta(bampath, fastapath):
	"""Return the merged reference, named after the last field of the FASTA header. A single reference is only renamed."""
	refs = list(SeqIO.parse(fastapath, 'fasta'))

	if len(refs) not in (1, 2):
		sys.exit(f"ERROR: Expected one or two references but found {len(refs)}.")
	if len(refs[0].description.split()) < 2:
		sys.exit("ERROR: Missing full header as the description entry.")

	merged = str(refs[0].seq)
	if len(refs) == 2:
		depths = read_depths(bampath)
		merged = merge_sequences(merged, str(refs[1].seq), *(depths[ref.id] for ref in refs))

	return SeqRecord(Seq(merged), id=refs[0].description.split()[-1], description='')


def main():
	args = get_args()
	SeqIO.write(make_merged_fasta(args.bam_file, args.ref_fasta), args.outfasta, 'fasta')


if __name__ == '__main__':
	main()
