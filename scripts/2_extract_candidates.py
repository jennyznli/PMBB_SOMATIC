#!/usr/bin/env python3
"""
Step 2 candidate table for one batch of samples: one row per sample x variant with
SEQ_QC == PASS (Mutect2 FILTER kept, not required to be PASS).

U2AF1: calls inside --regions (true locus + GRCh38 false duplicate) come only from the
realigned VCFs (1b); main-run Mutect2 calls there are dropped (counted in the log).

    python 2_extract_candidates.py -s S1,S2,... -p filter/PREFIX -u filter/u2af1/PREFIX \
        -r chr21:43092356-43108170,chr21:6484023-6499848 -o filter/candidates/batch_00.tsv.gz
"""
import argparse
import csv
import gzip
import subprocess
from collections import Counter

QUERY = '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/SEQ_QC[\t%DP\t%AD{1}\t%VAF\t%AF]\n'
COLS = ['sample_id', 'variant_id', 'chrom', 'pos', 'ref', 'alt', 'source', 'seq_qc', 'dp', 'ad', 'vaf',
        'm2_filter', 'm2_af']


def records(vcf, source):
    out = subprocess.run(['bcftools', 'query', '-f', QUERY, vcf], check=True, capture_output=True, text=True).stdout
    for line in out.splitlines():
        chrom, pos, ref, alt, filt, seq_qc, dp, ad, vaf, af = line.split('\t')
        yield {'variant_id': f'{chrom}_{pos}_{ref}_{alt}', 'chrom': chrom, 'pos': int(pos), 'ref': ref, 'alt': alt,
               'source': source, 'seq_qc': seq_qc, 'dp': dp, 'ad': ad, 'vaf': vaf, 'm2_filter': filt, 'm2_af': af}


def parse_region(r):
    chrom, span = r.split(':')
    start, end = span.split('-')
    return chrom, int(start), int(end)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-s', '--samples', required=True, help='Comma-separated sample IDs in this batch')
    p.add_argument('-p', '--vcf-prefix', required=True, help='Main VCFs: {prefix}.{sample}.vcf.gz')
    p.add_argument('-u', '--u2af1-prefix', required=True, help='Realigned U2AF1 VCFs: {prefix}.{sample}.u2af1.vcf.gz')
    p.add_argument('-r', '--regions', required=True, help='Comma-separated chr:start-end replaced by the U2AF1 VCFs')
    p.add_argument('-o', '--output', required=True, help='Output .tsv.gz')
    args = p.parse_args()

    regions = [parse_region(r) for r in args.regions.split(',')]
    in_u2af1 = lambda r: any(r['chrom'] == c and s <= r['pos'] <= e for c, s, e in regions)

    samples = args.samples.split(',')
    n = Counter()
    with gzip.open(args.output, 'wt', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=COLS, delimiter='\t')
        w.writeheader()
        for s in samples:
            for r in records(f'{args.vcf_prefix}.{s}.vcf.gz', 'mutect2'):
                if in_u2af1(r):
                    n['mutect2_u2af1_dropped'] += 1
                    n['mutect2_u2af1_dropped_pass'] += r['seq_qc'] == 'PASS'
                elif r['seq_qc'] == 'PASS':
                    w.writerow({'sample_id': s, **r})
                    n['mutect2'] += 1
            for r in records(f'{args.u2af1_prefix}.{s}.u2af1.vcf.gz', 'u2af1_realign'):
                n['u2af1_realign_all'] += 1
                if r['seq_qc'] == 'PASS':
                    w.writerow({'sample_id': s, **r})
                    n['u2af1_realign'] += 1

    print(f'{len(samples)} samples')
    for k in ['mutect2', 'u2af1_realign', 'u2af1_realign_all', 'mutect2_u2af1_dropped', 'mutect2_u2af1_dropped_pass']:
        print(f'  {k}: {n[k]}')


if __name__ == '__main__':
    main()
