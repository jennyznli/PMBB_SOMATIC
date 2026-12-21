"""
4b. CH whitelist flags + functional_candidate on 4a output (snake_case columns)

Whitelist dir (latest file per pattern):
  *_somatic_genes.txt      gene list: one gene per line, or a tsv w/ Gene (+ Accession) columns
  *_chip_missense.txt      Gene, AAChange
  *_chip_lof.txt           Gene
  *_chip_splice.txt        Gene
  *_chip_rules.tsv         gene, var_class, exons, aa_ranges, action, note

Added columns:
  ch_mis, ch_lof, ch_splice   CH missense / loss-of-function / splice match
  ch_exception                matches a gene-specific rule in *_chip_rules.tsv
  ch_manualreview             needs manual review
  ch_rule                     matching rule identifiers
  ch_transcript               mane_select == the gene list's Accession; '.' = no MANE / no Accession
  whitelist                   any of ch_mis / ch_lof / ch_splice / ch_exception (manual review alone is not a match)
  functional_candidate        functional_tier 1/2 OR whitelist
"""

import os
import re
import csv
import glob
import argparse

REQUIRED=['gene','consequence','amino_acids','protein_position','hgvsp','exon','intron','mane_select','functional_tier']

WL_COLS=['ch_mis','ch_lof','ch_splice','ch_exception','ch_manualreview','ch_rule','ch_transcript','whitelist','functional_candidate']

# maps VEP consequence term -> whitelist class ('&' consequences are split)
CLASS_OF={'missense_variant':'missense',
        'stop_gained':'nonsense',
        'frameshift_variant':'frameshift',
        'splice_acceptor_variant':'splice',
        'splice_donor_variant':'splice',
        'inframe_deletion':'inframe_deletion',
        'inframe_insertion':'inframe_insertion'}
CLASS_ALIASES={'lof':{'nonsense','frameshift'},'inframe':{'inframe_deletion','inframe_insertion'}}
VALID_CLASSES=set(CLASS_OF.values())|set(CLASS_ALIASES)

# gene list pattern
GENES_PATTERN='*_somatic_genes.txt'

# whitelist file reader, stores rows as a list of dicts
def _rows(path):
    with open(path,newline='') as fh:
        # '"#...' = a comment line Excel quoted on save
        lines=[l.replace('\r','') for l in fh if l.strip() and not l.lstrip('"').startswith('#')]
    return [{k.strip():(v or '').strip() for k,v in r.items()} for r in csv.DictReader(lines,delimiter='\t')]

# gene list -> {gene: accession}; a plain one-gene-per-line file (no header) gives accession ''
def _gene_accessions(path):
    with open(path) as fh:
        lines=[l.strip() for l in fh if l.strip() and not l.startswith('#')]
    if lines and lines[0].split('\t')[0]=='Gene':
        return {r['Gene']:r.get('Accession','') for r in _rows(path)}
    return {l.split('\t')[0]:'' for l in lines}

# returns the latest file matching a glob pattern
def _latest(d,pattern):
    hits=sorted(glob.glob(os.path.join(d,pattern)))
    if not hits:
        raise SystemExit(f'{d}: no file matching {pattern}')
    return hits[-1]

# parses protein position ranges as a list of (lo, hi) tuples
def _ranges(s):
    out=[]
    for part in (p.strip() for p in s.split(',') if p.strip()):
        lo,_,hi=part.partition('-')
        out.append((int(lo),int(hi or lo)))
    return out

# returns the first integer in a string, or None if none is found
def _first_int(s):
    m=re.match(r'\s*(\d+)',s or '')
    return int(m.group(1)) if m else None

# returns the first exon or intron number from an EXON / INTRON field
def _region_num(s):
    return _first_int(re.split(r'[|/]',s or '')[0])

# returns the residue span (lo, hi) of a variant: HGVSp (p.Met326IlefsTer19 -> 326, p.Glu746_Ala750del -> 746-750),
# else protein_position; None if neither has a position
HGVSP_RE=re.compile(r'p\.[A-Z][a-z]{2}(\d+)(?:_[A-Z][a-z]{2}(\d+))?')
def _aa_span(row):
    m=HGVSP_RE.search(row.get('hgvsp') or '')
    pos=[int(x) for x in (m.groups() if m else re.findall(r'\d+',(row['protein_position'] or '').split('/')[0])) if x]
    return (min(pos),max(pos)) if pos else None

# returns the whitelist classes for a VEP consequence string
def var_classes(consequence):
    return {CLASS_OF[t] for t in (consequence or '').split('&') if t in CLASS_OF}

# turns VEP amino acid and protein position fields into a single-residue protein change (compare w whitelist)
def protein_change(amino_acids,protein_position):
    ref,sep,alt=(amino_acids or '').partition('/')
    pos=(protein_position or '').strip()
    if sep and len(ref)==1 and len(alt)==1 and ref!='-' and alt!='-' and pos.isdigit():
        return f'{ref}{pos}{alt}'
    return None

class Whitelist:
    def __init__(self,wl_dir,rules_path=None):
        self.paths={'genes':_latest(wl_dir,GENES_PATTERN),
                    'missense':_latest(wl_dir,'*_chip_missense.txt'),
                    'lof':_latest(wl_dir,'*_chip_lof.txt'),
                    'splice':_latest(wl_dir,'*_chip_splice.txt'),
                    'rules':rules_path or _latest(wl_dir,'*_chip_rules.tsv')}
        self.accession=_gene_accessions(self.paths['genes'])
        self.missense={(r['Gene'],r['AAChange']) for r in _rows(self.paths['missense'])}
        self.lof_genes={r['Gene'] for r in _rows(self.paths['lof'])}
        self.splice_genes={r['Gene'] for r in _rows(self.paths['splice'])}
        self.rules=[]

        # parse the custom rules file
        for i,r in enumerate(_rows(self.paths['rules']),1):
            classes=set()

            # split the comma-separated list of variant classes
            for c in (x.strip() for x in r['var_class'].split(',') if x.strip()):
                if c not in VALID_CLASSES:
                    raise SystemExit(f'{self.paths["rules"]} row {i}: unknown var_class {c!r}')
                classes|=CLASS_ALIASES.get(c,{c})

            # check the action
            if r['action'] not in ('whitelist','manualreview'):
                raise SystemExit(f'{self.paths["rules"]} row {i}: action must be whitelist / manualreview')
            
            # create a label for the rule and add a restriction if present
            label=f"{r['gene']}_{r['var_class']}"
            restriction=r['exons'] or r['aa_ranges']
            if restriction:
                label+=f"_{restriction}"

            self.rules.append(dict(gene=r['gene'],classes=classes,exons=_ranges(r['exons']),
                                   aa=_ranges(r['aa_ranges']),action=r['action'],
                                   label=label))
                                
        unknown=sorted({r['gene'] for r in self.rules}-set(self.accession))
        if unknown:
            raise SystemExit(f'{self.paths["rules"]}: genes not in the gene list: {unknown}')

        # gene + class pairs a restricted whitelist rule owns -> gene-wide lists skip them
        self.restricted={(r['gene'],c) for r in self.rules if r['action']=='whitelist' and (r['exons'] or r['aa'])
                         for c in r['classes']}

    # checks whether a variant matches a specific, custom rule
    def _rule_hits(self,rule,classes,row):
        if not rule['classes']&classes:
            return False

        if rule['aa']:
            # check if the variant's residue span overlaps a range
            span=_aa_span(row)
            if span is None or not any(lo<=span[1] and span[0]<=hi for lo,hi in rule['aa']):
                return False

        if rule['exons']:
            # if it has an INTRON value
            if 'splice' in classes and row['intron'] not in ('','.'):
                n=_region_num(row['intron'])          # intron n = between exons n and n+1
                # check if the intron is adjacent to a whitelisted exon
                ok=n is not None and any(lo-1<=n<=hi for lo,hi in rule['exons'])
            else:
                # check if the exon is in the whitelist
                n=_region_num(row['exon'])
                ok=n is not None and any(lo<=n<=hi for lo,hi in rule['exons'])
            if not ok:
                return False
            
        return True

    def annotate(self,row):
        # initialize whitelist status and matching rules
        out={'ch_mis':False,'ch_lof':False,'ch_splice':False,'ch_exception':False,
             'ch_manualreview':False,'ch_rule':[],'ch_transcript':'.','whitelist':False}

        gene=row['gene']

        if gene in self.accession:
            classes=var_classes(row['consequence'])
            mane=(row['mane_select'] or '').split('.')[0]

            # TRUE / FALSE = MANE transcript (version dropped) matches the whitelist Accession; '.' = no MANE / Accession
            if mane and self.accession[gene]:
                out['ch_transcript']=mane==self.accession[gene]
            
            # check if missense and protein change is in the missense whitelist
            pc=protein_change(row['amino_acids'],row['protein_position'])
            if pc and (gene,pc) in self.missense:
                out['ch_mis']=True
                out['ch_rule'].append('missense')
            
            # check if variant is in a LoF gene
            lof=classes&CLASS_ALIASES['lof']
            if lof and gene in self.lof_genes and not any((gene,c) in self.restricted for c in lof):
                out['ch_lof']=True
                out['ch_rule'].append('lof')

            # check if variant is in a splice gene
            if 'splice' in classes and gene in self.splice_genes and (gene,'splice') not in self.restricted:
                out['ch_splice']=True
                out['ch_rule'].append('splice')
            
            # check if variant matches a custom rule
            for rule in self.rules:
                # go through each rule & skip if it does not match
                if rule['gene']!=gene or not self._rule_hits(rule,classes,row):
                    continue
                
                if rule['action']=='manualreview':
                    out['ch_manualreview']=True
                    out['ch_rule'].append('manual_review')
                    continue
                
                out['ch_exception']=True

                out['ch_rule'].append(f"{rule['label']}")

                hit=rule['classes']&classes

                out['ch_mis']|='missense' in hit
                out['ch_lof']|=bool(hit&CLASS_ALIASES['lof'])
                out['ch_splice']|='splice' in hit
            
            # overall whitelist flag
            out['whitelist']=out['ch_mis'] or out['ch_lof'] or out['ch_splice'] or out['ch_exception']
        
        # format output values
        out['ch_rule']='; '.join(out['ch_rule']) or '.'
        out['functional_candidate']=str(row['functional_tier']) in ('1','2') or out['whitelist']

        return {k:('TRUE' if v is True else 'FALSE' if v is False else v) for k,v in out.items()}

def main(argv=None):
    p=argparse.ArgumentParser(description='Add CH whitelist flags and functional_candidate to 4a output.')
    p.add_argument('-i','--input',required=True,help='4a functional TSV')
    p.add_argument('-o','--output',required=True,help='all rows + flags')
    p.add_argument('-c','--candidates',required=True,help='functional_candidate rows only')
    p.add_argument('--whitelist-dir',default='whitelist')
    p.add_argument('--rules',default=None,help='default: latest WHITELIST_DIR/*_chip_rules.tsv')
    args=p.parse_args(argv)
    wl=Whitelist(args.whitelist_dir,args.rules)
    n=n_wl=n_mr=n_fc=0
    with open(args.input,newline='') as fh, open(args.output,'w',newline='') as fo, open(args.candidates,'w',newline='') as fc:
        reader=csv.DictReader(fh,delimiter='\t')
        missing=[c for c in REQUIRED if c not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(f'{args.input} is missing columns: {missing}')
        fields=reader.fieldnames+[c for c in WL_COLS if c not in reader.fieldnames]
        w,wc=(csv.DictWriter(x,fieldnames=fields,delimiter='\t') for x in (fo,fc))
        w.writeheader(); wc.writeheader()
        for row in reader:
            row.update(wl.annotate(row))
            n+=1
            n_wl+=row['whitelist']=='TRUE'
            n_mr+=row['ch_manualreview']=='TRUE'
            w.writerow(row)
            if row['functional_candidate']=='TRUE':
                n_fc+=1
                wc.writerow(row)
    print(f'{n} rows: {n_wl} whitelisted, {n_mr} manual review, {n_fc} functional candidates')
    print('whitelist files: '+', '.join(f'{k}={v}' for k,v in wl.paths.items()))


if __name__=='__main__':
    main()
