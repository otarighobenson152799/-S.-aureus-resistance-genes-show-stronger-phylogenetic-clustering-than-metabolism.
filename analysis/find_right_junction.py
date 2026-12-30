import csv, glob

targets = [
    'GCF_039622745.1', 'GCF_039622675.1', 'GCF_984572965.1', 
    'GCF_965641745.1', 'GCF_003030085.1', 'GCF_900635255.1', 
    'GCF_000237265.1', 'GCF_982303325.1', 'GCF_982303505.1'
]

# Estimated end of cassette based on ccrA location (~47k) + buffer
CASSSETTE_END_ESTIMATE = 48000 

output_file = open('results/right_junction_coordinates.tsv', 'w')
output_file.write("Genome\tBakta_Contig\tSearch_Point\tClosest_Downstream_Gene\tGene_Start\tGene_Stop\tDistance\tProduct\n")

for acc in targets:
    bakta_files = glob.glob(f'genomes/all_3807/annotations/{acc}*/*_genomic.tsv')
    bakta_files = [b for b in bakta_files if 'hypotheticals' not in b and 'inference' not in b]
    if not bakta_files: continue
    
    bakta_file = bakta_files[0]
    closest_gene = None
    min_dist = 10000000
    main_contig = 'contig_1' # Assuming single contig as before
    
    try:
        with open(bakta_file) as f:
            reader = csv.reader(f, delimiter='\t')
            for row in reader:
                if row[0].startswith('#'): continue
                if len(row) < 8: continue
                
                g_contig = row[0]
                if g_contig != main_contig: continue
                
                g_start = int(row[2])
                g_stop = int(row[3])
                g_gene = row[6]
                g_prod = row[7]
                
                # Look for gene starting AFTER the estimated cassette end
                if g_start > CASSSETTE_END_ESTIMATE:
                    dist = g_start - CASSSETTE_END_ESTIMATE
                    if dist < min_dist:
                        min_dist = dist
                        closest_gene = (g_gene, g_start, g_stop, g_prod)
        
        if closest_gene:
            g_gene, g_start, g_stop, g_prod = closest_gene
            output_file.write(f"{acc}\t{main_contig}\t{CASSSETTE_END_ESTIMATE}\t{g_gene}\t{g_start}\t{g_stop}\t{min_dist}\t{g_prod}\n")
        else:
            output_file.write(f"{acc}\t{main_contig}\t{CASSSETTE_END_ESTIMATE}\tNO_DOWNSTREAM_FOUND\tNA\tNA\tNA\tNA\n")
            
    except Exception as e:
        print(f"Error {acc}: {e}")

output_file.close()
print("Done! Check results/right_junction_coordinates.tsv")
