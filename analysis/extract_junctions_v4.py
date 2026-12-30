import csv, glob, os

# Focus on the 9 mecC genomes first for debugging
targets = [
    'GCF_039622745.1', 'GCF_039622675.1', 'GCF_984572965.1', 
    'GCF_965641745.1', 'GCF_003030085.1', 'GCF_900635255.1', 
    'GCF_000237265.1', 'GCF_982303325.1', 'GCF_982303505.1'
]

output_file = open('results/junction_coordinates_v4.tsv', 'w')
output_file.write("Genome\tContig\tCassette_Start\tClosest_Upstream_Gene\tGene_Start\tGene_Stop\tDistance\tProduct\n")

for acc in targets:
    # 1. Get AMR coords
    amr_files = glob.glob(f'results/amrfinder/{acc}*_genomic.tsv')
    if not amr_files: continue
    amr_file = amr_files[0]
    
    cass_start = None
    contig = None
    
    with open(amr_file) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            elem_name = row.get('Element name', '').lower()
            elem_sym = row.get('Element symbol', '').lower()
            if 'pbp2a' in elem_name or 'meca' in elem_sym or 'mecc' in elem_name or 'mecc' in elem_sym:
                try:
                    contig = row['Contig id']
                    cass_start = int(row['Start'])
                    break
                except: continue
    
    if not cass_start: continue
    
    # 2. Get Bakta genes
    bakta_files = glob.glob(f'genomes/all_3807/annotations/{acc}*/*_genomic.tsv')
    bakta_files = [b for b in bakta_files if 'hypotheticals' not in b and 'inference' not in b]
    if not bakta_files: continue
    
    closest_gene = None
    min_dist = 1000000 # 1Mb
    
    try:
        with open(bakta_files[0]) as f:
            reader = csv.reader(f, delimiter='\t')
            for row in reader:
                if row[0].startswith('#'): continue
                if len(row) < 8: continue
                g_contig, g_start, g_stop = row[0], int(row[2]), int(row[3])
                g_gene, g_prod = row[6], row[7]
                
                if g_contig == contig and g_stop < cass_start:
                    dist = cass_start - g_stop
                    if dist < min_dist:
                        min_dist = dist
                        closest_gene = (g_gene, g_start, g_stop, g_prod)
    except Exception as e:
        print(f"Error {acc}: {e}")
        continue
        
    if closest_gene:
        g_gene, g_start, g_stop, g_prod = closest_gene
        output_file.write(f"{acc}\t{contig}\t{cass_start}\t{g_gene}\t{g_start}\t{g_stop}\t{min_dist}\t{g_prod}\n")
    else:
        output_file.write(f"{acc}\t{contig}\t{cass_start}\tNO_UPSTREAM_GENE_FOUND\tNA\tNA\tNA\tNA\n")

output_file.close()
print("Done. Check results/junction_coordinates_v4.tsv")
