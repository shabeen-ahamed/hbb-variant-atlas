import re
import pandas as pd
import matplotlib.pyplot as plt

# Load cleaned datasets
clinvar = pd.read_csv('data/hbb_hba_grch38.csv')
gnomad = pd.read_csv('results/tables/gnomad_af_table.csv')

WANT = ['HBB', 'HBA1', 'HBA2']

# ---------------------------------------------------------
# FIGURE 1: ClinVar Classification Counts by Gene
# ---------------------------------------------------------
bucket_map = {
    'Pathogenic': 'P',
    'Pathogenic/Likely pathogenic': 'P/LP',
    'Likely pathogenic': 'LP',
    'Uncertain significance': 'VUS',
    'Conflicting': 'Conflict',
    'Likely benign': 'LB',
    'Benign/Likely benign': 'B/LB',
    'Benign': 'B',
    'Other': 'Other',
    'Other / mixed': 'Other'
}
clinvar['short_bucket'] = clinvar['bucket'].map(bucket_map)
order = ['P', 'P/LP', 'LP', 'VUS', 'Conflict', 'LB', 'B/LB', 'B', 'Other']

counts = {g: [0]*len(order) for g in WANT}
gene_totals = {g: 0 for g in WANT}
plp_totals = {g: 0 for g in WANT}

for _, row in clinvar.iterrows():
    genes = {x.strip() for x in str(row['GeneSymbol']).split(';')}
    b = row['short_bucket']
    idx = order.index(b)
    for g in WANT:
        if g in genes:
            counts[g][idx] += 1
            gene_totals[g] += 1
            if b in {'P', 'P/LP', 'LP'}:
                plp_totals[g] += 1

print("=== ClinVar Unique GRCh38 Counts by Gene ===")
for g in WANT:
    print(f"{g}: {gene_totals[g]} total unique GRCh38 | {plp_totals[g]} P/LP family")

fig, ax = plt.subplots(figsize=(10, 4.8))
x = range(len(order))
w = 0.26
colors = ['#1f77b4', '#b84a27', '#1b7837']

for i, g in enumerate(WANT):
    ax.bar([pos + (i - 1)*w for pos in x], counts[g], width=w, label=g, color=colors[i])

ax.set_xticks(list(x))
ax.set_xticklabels(order)
ax.set_ylabel('Unique GRCh38 ClinVar variation IDs')
ax.set_title('How ClinVar classified the unique variants (split-gene filter)')
ax.legend(frameon=False)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()
plt.savefig('results/figures/hb_class_bars.png', dpi=150)
plt.close()

# ---------------------------------------------------------
# FIGURE 2: gnomAD v4 Joint Allele Frequencies
# ---------------------------------------------------------
pops = ['AFR', 'SAS', 'EAS', 'AMR', 'MID', 'NFE']
alleles = [
    ('HbS', 'HbS\n(rs334, c.20A>T)', '#b01e68'),
    ('HbE', 'HbE\n(rs33950507, c.79G>A)', '#c84b11'),
    ('IVS15', 'IVS-I-5 G>C\n(rs33915217, c.92+5G>C)', '#1a56db')
]

fig, axes = plt.subplots(1, 3, figsize=(12, 4.2))
for ax, (code, title, col) in zip(axes, alleles):
    sub = gnomad[gnomad['Allele'] == code].set_index('Population').reindex(pops)
    vals = sub['AF_percent'].values
    bars = ax.bar(pops, vals, color=col, width=0.6)
    ax.set_title(title, fontsize=10)
    ax.set_ylim(0, max(vals) * 1.15)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    for bar, v in zip(bars, vals):
        if v >= 0.05:
            ax.text(bar.get_x() + bar.get_width()/2, v + max(vals)*0.02,
                    f"{v:.3f}%" if v < 1 else f"{v:.2f}%",
                    ha='center', va='bottom', fontsize=8)

axes[0].set_ylabel('Joint allele frequency (%)')
fig.suptitle('gnomAD v4 joint allele frequencies across ancestry groups', fontsize=12, y=1.02)
plt.tight_layout()
plt.savefig('results/figures/hb_af_bars.png', dpi=150, bbox_inches='tight')
plt.close()

# ---------------------------------------------------------
# FIGURE 3: HBB Protein Lollipop Plot (P/LP Missense)
# ---------------------------------------------------------
hbb_plp = clinvar[
    clinvar['GeneSymbol'].apply(lambda s: 'HBB' in {x.strip() for x in str(s).split(';')}) &
    clinvar['short_bucket'].isin(['P', 'P/LP', 'LP'])
].copy()

missense_rows = []
for _, row in hbb_plp.iterrows():
    m = re.search(r'\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)', str(row['Name']))
    if m and m.group(1) != m.group(3):
        missense_rows.append({'pos': int(m.group(2)), 'bucket': row['short_bucket']})

mdf = pd.DataFrame(missense_rows)
print(f"\nHBB P/LP parseable missense alleles: {len(mdf)} across {mdf['pos'].nunique()} codons")

codon_stats = []
for pos, grp in mdf.groupby('pos'):
    bs = set(grp['bucket'])
    if bs == {'P'}:
        cat = 'Only Pathogenic'
    elif bs == {'LP'}:
        cat = 'Only Likely pathogenic'
    else:
        cat = 'Mixed P and LP at codon'
    codon_stats.append({'pos': pos, 'count': len(grp), 'cat': cat})

cdf = pd.DataFrame(codon_stats)

fig, ax = plt.subplots(figsize=(12, 4.5))
cat_colors = {
    'Only Pathogenic': '#c81e1e',
    'Only Likely pathogenic': '#9a5b13',
    'Mixed P and LP at codon': '#7e3af2'
}

for cat, col in cat_colors.items():
    sub = cdf[cdf['cat'] == cat]
    ax.vlines(sub['pos'], 0, sub['count'], color='#6b7280', linewidth=0.9, zorder=2)
    ax.scatter(sub['pos'], sub['count'], color=col, label=cat, s=28, zorder=3)

# Draw exon track (1-30, 31-104, 105-147)
exons = [(1, 30, 'Exon 1', '#bfdbfe'), (31, 104, 'Exon 2', '#bbf7d0'), (105, 147, 'Exon 3', '#fde68a')]
for start, end, label, ecol in exons:
    ax.axvspan(start, end, ymin=0, ymax=0.04, color=ecol, zorder=1)
    ax.text((start + end)/2, -0.45, label, ha='center', va='top', fontsize=8, color='#374151')

# Annotate HbS (7), HbE (27), and IVS-I-5 (after codon 30)
hbs_y = cdf.loc[cdf['pos'] == 7, 'count'].values[0]
hbe_y = cdf.loc[cdf['pos'] == 27, 'count'].values[0]
ax.annotate('Glu7Val\n(HbS)', xy=(7, hbs_y), xytext=(7, hbs_y + 1.3),
            ha='center', fontsize=8, arrowprops=dict(arrowstyle='->', lw=0.8))
ax.annotate('Glu27Lys\n(HbE)', xy=(27, hbe_y), xytext=(27, hbe_y + 1.3),
            ha='center', fontsize=8, arrowprops=dict(arrowstyle='->', lw=0.8))
ax.annotate('IVS-I-5 G>C is in the first intron\n(after codon 30), so it is not a dot here',
            xy=(30.5, 0.2), xytext=(52, max(cdf['count']) * 0.9),
            ha='center', fontsize=8, color='#1d4ed8',
            arrowprops=dict(arrowstyle='->', color='#1d4ed8', lw=0.8))

ax.set_xlim(0, 150)
ax.set_ylim(0, max(cdf['count']) + 2.5)
ax.set_xlabel('Amino-acid position on HBB (codon 1 includes the starting methionine)')
ax.set_ylabel('P/LP missense alleles at this codon')
ax.set_title('HBB lollipop: ClinVar Pathogenic / Likely pathogenic missense (GRCh38)')
ax.legend(frameon=False, loc='upper right')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()
plt.savefig('results/figures/hb_lollipop.png', dpi=150)
plt.close()

print("Saved all 3 figures to results/figures/")
