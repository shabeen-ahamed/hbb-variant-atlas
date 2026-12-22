import json
import requests
import pandas as pd

API = 'https://' + 'gnomad.' + 'broadinstitute.org/api'

query = '''
{
  HbS: variant(variantId: "11-5227002-T-A", dataset: gnomad_r4) { ...F }
  HbE: variant(variantId: "11-5226943-C-T", dataset: gnomad_r4) { ...F }
  IVS15: variant(variantId: "11-5226925-C-G", dataset: gnomad_r4) { ...F }
}
fragment F on VariantDetails {
  variant_id
  rsids
  joint {
    ac
    an
    homozygote_count
    filters
    populations { id ac an homozygote_count }
  }
}
'''

r = requests.post(
    API,
    json={'query': query},
    headers={'User-Agent': 'hbb-variant-atlas (student project)'},
    timeout=60
)
r.raise_for_status()
raw_data = r.json()

with open('results/tables/gnomad_raw.json', 'w', encoding='utf-8') as f:
    json.dump(raw_data, f, indent=2)

TARGET_POPS = {'afr', 'sas', 'eas', 'amr', 'mid', 'nfe'}
rows = []

for allele_name, vdata in raw_data['data'].items():
    joint = vdata['joint']
    flags = ','.join(joint['filters']) if joint['filters'] else 'PASS'
    for pop in joint['populations']:
        if pop['id'] in TARGET_POPS:
            ac = pop['ac']
            an = pop['an']
            af_pct = (ac / an * 100) if an > 0 else 0.0
            rows.append({
                'Allele': allele_name,
                'VariantID': vdata['variant_id'],
                'Population': pop['id'].upper(),
                'AC': ac,
                'AN': an,
                'AF_percent': round(af_pct, 4),
                'Homozygotes': pop['homozygote_count'],
                'Filters': flags
            })

df = pd.DataFrame(rows)
df.to_csv('results/tables/gnomad_af_table.csv', index=False)

print("=== gnomAD v4 Joint Allele Frequencies (%) ===")
print(df.to_string(index=False))
print("\nSaved raw JSON to results/tables/gnomad_raw.json")
print("Saved AF table to results/tables/gnomad_af_table.csv")
