"""
Flatten a VEP-annotated sites-only VCF to one row per consequence:
1. Keep genes in --genes and MANE Select / MANE Plus Clinical / PICK consequences
2. Rename / drop columns per --mapping (old_name -> new_name, keep = no drops)
3. Add derived columns spliceai_ds_max, gnomade_max_af

Usage:
    python 3_vep_vcf_parser.py -i annotated.vcf -o output.tsv -g genes.txt -m vep_column_mapping.tsv
"""
import csv
import argparse
import vcfpy

GNOMAD_GRPMAX = ['AFR', 'AMR', 'EAS', 'NFE', 'SAS']
SPLICEAI_DS = ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']


def max_float(vals):
    nums = []
    for v in vals:
        try:
            nums.append(float(v))
        except (TypeError, ValueError):
            pass
    return max(nums) if nums else '.'


def parse_vep_vcf(vcf_path):
    """Yield one dict per ANN consequence, with VEP field names."""
    reader = vcfpy.Reader.from_path(vcf_path)
    desc = reader.header.get_info_field_info('ANN').description
    fields = [f.strip() for f in desc.split('Format:')[1].strip().strip('"').split('|')]
    for rec in reader:
        site = {'ID': ';'.join(rec.ID) or '.', 'Chr': rec.CHROM, 'Start': rec.POS, 'REF': rec.REF,
                'ALT': rec.ALT[0].value if rec.ALT else '.', 'FILTER': ';'.join(rec.FILTER) or 'PASS'}
        ann = rec.INFO.get('ANN', [])
        for s in [ann] if isinstance(ann, str) else ann:
            yield {**site, **dict(zip(fields, s.split('|')))}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-i', '--input', required=True, help='VEP-annotated VCF')
    p.add_argument('-o', '--output', required=True, help='Output TSV')
    p.add_argument('-g', '--genes', required=True, help='Gene list (one per line)')
    p.add_argument('-m', '--mapping', required=True, help='Column mapping TSV')
    args = p.parse_args()

    genes = {l.strip().upper() for l in open(args.genes) if l.strip()}
    mapping = list(csv.DictReader(open(args.mapping), delimiter='\t'))
    rename = {m['old_name']: m['new_name'] for m in mapping if m['old_name']}
    drop = {m['old_name'] for m in mapping if m['keep'].lower() == 'no'}

    records, n = [], 0
    for r in parse_vep_vcf(args.input):
        n += 1
        if r.get('SYMBOL', '').upper() not in genes:
            continue
        if r.get('PICK') != '1' and all(r.get(k, '') in ('', '.') for k in ('MANE_SELECT', 'MANE_PLUS_CLINICAL')):
            continue
        r['spliceai_ds_max'] = max_float(r.get(k) for k in SPLICEAI_DS)
        r['gnomade_max_af'] = max_float(r.get(f'gnomADe_{g}_AF') for g in GNOMAD_GRPMAX)
        records.append({rename.get(k, k): v for k, v in r.items() if k not in drop})
    print(f"Kept {len(records)} of {n} consequences (target genes; MANE Select / Plus Clinical / PICK)")

    present = set().union(*records) if records else set()
    order = [m['new_name'] for m in mapping if m['new_name'] in present]
    unmapped = sorted(present - set(order))
    if unmapped:
        print(f"Unmapped columns (kept, add to mapping): {', '.join(unmapped)}")
    with open(args.output, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=order + unmapped, delimiter='\t', restval='.')
        w.writeheader()
        w.writerows(records)


if __name__ == '__main__':
    main()
