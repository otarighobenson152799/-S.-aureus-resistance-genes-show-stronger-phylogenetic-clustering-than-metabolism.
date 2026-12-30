import pandas as pd
import matplotlib.pyplot as plt

print("Generating final accurate table with clean names...")

# 1. Load data
df = pd.read_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t')
df['total'] = df['n_pos'] + df['n_neg']
df['prevalence'] = (df['n_pos'] / df['total']) * 100
df = df.sort_values('D')

# Select Top 10 Clonal and Top 10 HGT
top_clonal = df.head(10)
top_hgt = df.tail(10)
table_df = pd.concat([top_clonal, top_hgt])

# 2. Clean up the long names (Fixes the cut-off text)
clean_names = []
for name in table_df['reaction_name']:
    if 'Acetyl CoA C acyltransferase' in name or 'Acyl CoA dehydrogenase' in name:
        clean_names.append('Fatty acid oxidation enzyme')
    elif '3 hydroxyacyl CoA dehydratase' in name:
        clean_names.append('3-hydroxyacyl-CoA dehydratase')
    elif 'Imidazoleglycerol-phosphate' in name:
        clean_names.append('Imidazoleglycerol-P dehydratase')
    elif 'Ribitol transport in via' in name:
        clean_names.append('Ribitol transport (symport)')
    elif 'Fe-enterobactin transport' in name or 'robactin transport' in name:
        clean_names.append('Fe-enterobactin transport')
    elif 'Aromatic amino acid' in name:
        clean_names.append('Aromatic amino acid aminotransferase')
    elif 'L-serine via sodium' in name:
        clean_names.append('L-serine transport (symport)')
    elif 'Dodecenyl coa' in name:
        clean_names.append('Dodecenyl-CoA isomerase')
    elif 'Carbamate kinase' in name:
        clean_names.append('Carbamate kinase')
    elif 'Glutamine synthetase' in name:
        clean_names.append('Glutamine synthetase')
    elif 'CTP synthase' in name:
        clean_names.append('CTP synthase')
    elif 'Enterobactin hydrolase' in name:
        clean_names.append('Enterobactin hydrolase')
    elif 'Pyruvate oxidase' in name:
        clean_names.append('Pyruvate oxidase')
    elif 'Ribitol dehydrogenase' in name:
        clean_names.append('Ribitol dehydrogenase')
    elif 'Nucleoside-triphosphatase' in name:
        clean_names.append('Nucleoside-triphosphatase (UTP)')
    elif 'MCBTS3' in name:
        clean_names.append('Mycobactin biosynthesis protein')
    else:
        clean_names.append(name[:40]) # Fallback

table_df['clean_name'] = clean_names

# 3. Format for display
display_df = table_df[['clean_name', 'prevalence', 'n_pos', 'D', 'p_brownian', 'signal_type']].copy()
display_df.columns = ['Reaction Name', 'Prevalence', 'N Genomes', 'D-statistic', 'p_brownian', 'Signal Type']

display_df['Prevalence'] = display_df['Prevalence'].apply(lambda x: f"{x:.1f}%")
display_df['D-statistic'] = display_df['D-statistic'].apply(lambda x: f"{x:.3f}" if pd.notna(x) else "NA")
display_df['p_brownian'] = display_df['p_brownian'].apply(lambda x: f"{x:.3f}" if pd.notna(x) else "NA")

# 4. Create Figure
fig, ax = plt.subplots(figsize=(16, 12)) # Wider figure
ax.axis('tight')
ax.axis('off')

table = ax.table(cellText=display_df.values,
                 colLabels=display_df.columns,
                 cellLoc='center',
                 loc='center')

table.auto_set_font_size(False)
table.set_fontsize(11)
table.scale(1.2, 1.8) # Make cells wider and taller

# Style Header
for i in range(6):
    table[0, i].set_facecolor('#2C3E50')
    table[0, i].set_text_props(color='white', weight='bold', fontsize=12)

# Style Rows
for i in range(1, len(display_df) + 1):
    signal = display_df.iloc[i-1]['Signal Type']
    color = '#D6EAF8' if signal == 'Clonal' else '#FADBD8' 
    for j in range(6):
        table[i, j].set_facecolor(color)
        table[i, j].set_text_props(fontsize=10)

# Title
ax.set_title('Table 1: Top Metabolic Reactions by Phylogenetic Signal', 
             fontsize=16, fontweight='bold', pad=20)
ax.text(0.5, 1.02, 
        'Clonal traits (Blue) are lineage markers; HGT-associated traits (Red) are mobile/niche-adaptive.', 
        ha='center', va='bottom', transform=ax.transAxes, fontsize=12, style='italic')

plt.tight_layout()
plt.savefig('Manuscript/metabolic_reactions_summary_table_FINAL.pdf', bbox_inches='tight', dpi=300)
plt.savefig('Manuscript/metabolic_reactions_summary_table_FINAL.png', bbox_inches='tight', dpi=300)

print("✓ Final accurate table saved to Manuscript/metabolic_reactions_summary_table_FINAL.pdf")
