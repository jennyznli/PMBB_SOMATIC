"""
4a. Functional prioritization of unique variant annotations (snake_case columns from step 3).

Filters (rows dropped): target gene, biotype == protein_coding, MANE Select or MANE Plus Clinical.
Tier (assigned in order 1, 4, 2, 3):
  1  ClinVar P/LP, AutoGVP P/LP or OncoKB oncogenic / likely oncogenic
  4  ClinVar or AutoGVP B/LB
  2  LOFTEE HC, AlphaMissense likely_pathogenic or spliceai_ds_max >= 0.5
  3  other
tier_reason lists every matched criterion, so conflicts (e.g. oncokb;clinvar_blb) stay visible.

Usage:
    python 4a_functional.py -i annotations/chr*.annotations.tsv -g genes.txt -o functional.tsv
"""
import csv
import argparse

MISSING = ('', '.')


def clin(v, term):
    v = (v or '').lower()
    return term in v and 'conflicting' not in v


def spliceai_high(v):
    try:
        return float(v) >= 0.5
    except (TypeError, ValueError):
        return False


CRITERIA = [  # (name, tier, test)
    ('clinvar_plp', 1, lambda r: clin(r.get('clinvar_clnsig'), 'pathogenic')),
    ('autogvp_plp', 1, lambda r: clin(r.get('autogvp_classification'), 'pathogenic')),
    ('oncokb', 1, lambda r: r.get('oncokb_oncogenic') in ('Oncogenic', 'Likely Oncogenic')),
    ('clinvar_blb', 4, lambda r: clin(r.get('clinvar_clnsig'), 'benign')),
    ('autogvp_blb', 4, lambda r: clin(r.get('autogvp_classification'), 'benign')),
    ('loftee_hc', 2, lambda r: r.get('loftee_lof') == 'HC'),
    ('alphamissense_lp', 2, lambda r: r.get('alphamissense_class') == 'likely_pathogenic'),
    ('spliceai', 2, lambda r: spliceai_high(r.get('spliceai_ds_max'))),
]


def tier(row):
    hits = [(name, t) for name, t, test in CRITERIA if test(row)]
    tiers = {t for _, t in hits}
    best = next((t for t in (1, 4, 2) if t in tiers), 3)
    return best, ';'.join(n for n, _ in hits) or '.'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-i', '--input', nargs='+', required=True, help='Annotation TSVs from step 3')
    p.add_argument('-g', '--genes', required=True, help='Gene list (one per line)')
    p.add_argument('-o', '--output', required=True)
    args = p.parse_args()

    genes = {l.strip().upper() for l in open(args.genes) if l.strip()}
    filters = [('gene', lambda r: r['gene'].upper() in genes),
               ('protein_coding', lambda r: r['biotype'] == 'protein_coding'),
               ('mane', lambda r: r['mane_select'] not in MISSING or r['mane_plus_clinical'] not in MISSING)]

    rows, fields = [], []
    for path in args.input:
        with open(path, newline='') as f:
            reader = csv.DictReader(f, delimiter='\t')
            fields += [c for c in reader.fieldnames or [] if c not in fields]
            rows += list(reader)
    print(f'{len(rows)} annotation rows')
    for name, keep in filters:
        rows = [r for r in rows if keep(r)]
        print(f'  after {name}: {len(rows)}')

    for r in rows:
        r['functional_tier'], r['tier_reason'] = tier(r)
    with open(args.output, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields + ['functional_tier', 'tier_reason'], delimiter='\t', restval='.')
        w.writeheader()
        w.writerows(rows)
    for t in (1, 2, 3, 4):
        print(f'  tier {t}: {sum(r["functional_tier"] == t for r in rows)}')


if __name__ == '__main__':
    main()
