import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

print("Loading accurate phylogenetic signal data...")
# Load the final file that has the real D-statistics and BiGG names
df = pd.read_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t')

# Calculate prevalence percentage
df['total'] = df['n_pos'] + df['n_neg']
df['prevalence'] = (df['n_pos'] / df['total']) * 100

# Sort by D-statistic (Most Clonal -> Most HGT)
df = df.sort_values('D')

# Select Top 10 Clonal (lowest D) and Top 10 HGT (highest D)
top_clonal = df.head(10)
top_hgt = df.tail(10)
table_df = pd.concat([top_clonal, top_hgt])

# Format columns for display
display_df = table_df[['reaction_name', 'prevalence', 'n_pos', 'D', 'p_brownian', 'signal_type']].copy()
display_df['prevalence'] = display_df['prevalence'].apply(lambda x: f"{x:.1f}%")
display_df['D'] = display_df['D'].apply(lambda x: f"{x:.3f}" if pd.notna(x) else "NA")
display_df['p_brownian'] = display_df['p_brownian'].apply(lambda x: f"{x:.3f}" if pd.notna(x) else "NA")

# Create the figure
fig, ax = plt.subplots(figsize=(14, 12))
ax.axis('tight')
ax.axis('off')

# Build the table
table = ax.table(cellText=display_df.values,
                 colLabels=['Reaction Name', 'Prevalence', 'N Genomes', 'D-statistic', 'p_brownian', 'Signal Type'],
                 cellLoc='center',
                 loc='center')

table.auto_set_font_size(False)
table.set_fontsize(10)
table.scale(1, 1.6) # Make rows taller for readability

# Style the header
for i in range(6):
    table[0, i].set_facecolor('#2C3E50')
    table[0, i].set_text_props(color='white', weight='bold', fontsize=11)

# Style the rows based on Signal Type
for i in range(1, len(display_df) + 1):
    signal = display_df.iloc[i-1]['signal_type']
    # Light Blue for Clonal, Light Red for HGT
    color = '#D6EAF8' if signal == 'Clonal' else '#FADBD8' 
    for j in range(6):
        table[i, j].set_facecolor(color)
        table[i, j].set_text_props(fontsize=9)

# Add a clear title and subtitle
ax.set_title('Table 1: Top Metabolic Reactions by Phylogenetic Signal', 
             fontsize=16, fontweight='bold', pad=20)
ax.text(0.5, 1.05, 
        'Clonal traits (Blue) are lineage markers; HGT-associated traits (Red) are mobile/niche-adaptive.', 
        ha='center', va='bottom', transform=ax.transAxes, fontsize=12, style='italic')

plt.tight_layout()
plt.savefig('Manuscript/metabolic_reactions_summary_table_v2.pdf', bbox_inches='tight', dpi=300)
plt.savefig('Manuscript/metabolic_reactions_summary_table_v2.png', bbox_inches='tight', dpi=300)

print("✓ Accurate summary table saved to Manuscript/metabolic_reactions_summary_table_v2.pdf")
