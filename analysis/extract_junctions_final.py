import csv, glob, os

# Target genomes
targets = [
    'GCF_039622745.1', 'GCF_039622675.1', 'GCF_984572965.1', 
    'GCF_965641745.1', 'GCF_003030085.1', 'GCF_900635255.1', 
    'GCF_000237265.1', 'GCF_982303325.1', 'GCF_982303505.1'
]

output_file = open('results/junction_coordinates_final.tsv', 'w')
output_file.write("Genome\tBakta_Contig\tCassette_Start\tClosest_Upstream_Gene\tGene_Start\tGene_Stop\tDistance\tProduct\n")

for acc in targets:
    # 1. Get AMR coords (we only need the Start coordinate, ignore contig name for matching)
    amr_files = glob.glob(f'results/amrfinder/{acc}*_genomic.tsv')
    if not amr_files: 
        print(f"Skipping {acc}: No AMR file")
        continue
    amr_file = amr_files[0]
    
    cass_start = None
    
    with open(amr_file) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            elem_name = row.get('Element name', '').lower()
            elem_sym = row.get('Element symbol', '').lower()
            if 'pbp2a' in elem_name or 'meca' in elem_sym or 'mecc' in elem_name or 'mecc' in elem_sym:
                try:
                    cass_start = int(row['Start'])
                    break
                except: continue
    
    if not cass_start: 
        print(f"Skipping {acc}: No mecA/mecC coords found")
        continue
    
    # 2. Get Bakta genes (Assume primary contig is the one with dnaA or the longest)
    bakta_files = glob.glob(f'genomes/all_3807/annotations/{acc}*/*_genomic.tsv')
    bakta_files = [b for b in bakta_files if 'hypotheticals' not in b and 'inference' not in b]
    if not bakta_files: 
        print(f"Skipping {acc}: No Bakta file")
        continue
    
    bakta_file = bakta_files[0]
    
    # Parse Bakta to find ALL genes on the main contig (usually contig_1)
    # We will collect genes from the contig that contains 'dnaA' or is the longest
    genes_on_main_contig = []
    main_contig_name = None
    
    try:
        with open(bakta_file) as f:
            reader = csv.reader(f, delimiter='\t')
            for row in reader:
                if row[0].startswith('#'): continue
                if len(row) < 8: continue
                
                g_contig = row[0]
                g_gene = row[6]
                
                # Identify main contig: look for dnaA or just take the first one if simple
                if g_gene == 'dnaA':
                    main_contig_name = g_contig
                
                # Store all genes for now, we'll filter by main_contig later
                genes_on_main_contig.append({
                    'contig': g_contig,
                    'start': int(row[2]),
                    'stop': int(row[3]),
                    'gene': g_gene,
                    'product': row[7]
                })
        
        # If we didn't find dnaA, assume the most frequent contig or 'contig_1'
        if not main_contig_name:
            # Fallback: use 'contig_1' if it exists, else first seen
            if any(g['contig'] == 'contig_1' for g in genes_on_main_contig):
                main_contig_name = 'contig_1'
            else:
                main_contig_name = genes_on_main_contig[0]['contig']
                
        # Filter to only the main contig
        filtered_genes = [g for g in genes_on_main_contig if g['contig'] == main_contig_name]
        
        # Find closest upstream gene
        closest_gene = None
        min_dist = 10000000
        
        for g in filtered_genes:
            if g['stop'] < cass_start:
                dist = cass_start - g['stop']
                if dist < min_dist:
                    min_dist = dist
                    closest_gene = g
        
        if closest_gene:
            output_file.write(f"{acc}\t{main_contig_name}\t{cass_start}\t{closest_gene['gene']}\t{closest_gene['start']}\t{closest_gene['stop']}\t{min_dist}\t{closest_gene['product']}\n")
        else:
            output_file.write(f"{acc}\t{main_contig_name}\t{cass_start}\tNO_UPSTREAM_FOUND\tNA\tNA\tNA\tNA\n")
            
    except Exception as e:
        print(f"Error processing {acc}: {e}")
        continue

output_file.close()
print("Done! Check results/junction_coordinates_final.tsv")
