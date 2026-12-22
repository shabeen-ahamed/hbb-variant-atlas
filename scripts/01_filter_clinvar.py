import gzip
import csv
import pandas as pd

WANT = {'HBB', 'HBA1', 'HBA2'}

def genes_of(s):
    return {g.strip() for g in (s or '').split(';') if g.strip()}

def bucket(sig):
    s = (sig or '').lower()
    if 'conflict' in s: return 'Conflicting'
    if 'uncertain' in s: return 'Uncertain significance'
    if 'pathogenic' in s and 'benign' in s: return 'Other / mixed'
    if 'pathogenic/likely pathogenic' in s: return 'Pathogenic/Likely pathogenic'
    if 'likely pathogenic' in s: return 'Likely pathogenic'
    if 'pathogenic' in s: return 'Pathogenic'
    if 'benign/likely benign' in s: return 'Benign/Likely benign'
    if 'likely benign' in s: return 'Likely benign'
    if 'benign' in s: return 'Benign'
    return 'Other'

rows = []
with gzip.open('data/variant_summary.txt.gz', 'rt', encoding='utf-8') as f:
    reader = csv.DictReader(f, delimiter='\t')
    for rec in reader:
        if genes_of(rec['GeneSymbol']) & WANT:
            rows.append(rec)

by_vid = {}
for r in rows:
    vid = r['VariationID']
    if vid not in by_vid or (r['Assembly'] == 'GRCh38' and by_vid[vid]['Assembly'] != 'GRCh38'):
        by_vid[vid] = r

g38 = [r for r in by_vid.values() if r['Assembly'] == 'GRCh38']

for r in g38:
    r['bucket'] = bucket(r['ClinicalSignificance'])

print('Total rows (any assembly):', len(rows))
print('Unique VariationIDs:', len(by_vid))
print('GRCh38 unique variants:', len(g38))
print('HbS (15333) present?:', any(r['VariationID'] == '15333' for r in g38))

df = pd.DataFrame(g38)
cols = [
    'VariationID', 'GeneSymbol', 'Type', 'Name', 'RS# (dbSNP)', 
    'ClinicalSignificance', 'bucket', 'ReviewStatus', 'Chromosome', 
    'PositionVCF', 'ReferenceAlleleVCF', 'AlternateAlleleVCF', 'PhenotypeList'
]
df[cols].to_csv('data/hbb_hba_grch38.csv', index=False)
print('Saved clean table to data/hbb_hba_grch38.csv')
