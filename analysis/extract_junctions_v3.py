import csv, glob, os

# Target genomes
targets = {
    'mecC': [
        'GCF_039622745.1', 'GCF_039622675.1', 'GCF_984572965.1', 
        'GCF_965641745.1', 'GCF_003030085.1', 'GCF_900635255.1', 
        'GCF_000237265.1', 'GCF_982303325.1', 'GCF_982303505.1'
    ],
    'degraded_mrsa': []
}

if os.path.exists('results/degraded_mrsa_no_blaZ.txt'):
    with open('results/degraded_mrsa_no_blaZ.txt') as f:
        targets['degraded_mrsa'] = [line.strip().split()[0] for line in f if line.strip()]

output_file = open('results/junction_coordinates_v3.tsv', 'w')
output_file.write("Genome\tGroup\tContig\tCassette_Start\tCassette_End\tLeft_Flank_Gene\tLeft_Flank_Product\tNotes\n")

processed = 0
missing = 0

print("Starting coordinate-based extraction...")

for acc in list(targets['mecC']) + list(targets['degraded_mrsa']):
    group = 'mecC' if acc in targets['mecC'] else 'Degraded_MRSA'
    
    # 1. Find AMRFinderPlus file for coordinates
    amr_files = glob.glob(f'results/amrfinder/{acc}*_genomic.tsv')
    if not amr_files:
        output_file.write(f"{acc}\t{group}\tNA\tNA\tNA\tNA\tNA\tNo AMR file found\n")
        missing += 1
        continue
    
    amr_file = amr_files[0]
    
    # 2. Parse AMRFinderPlus to get mecA/mecC coordinates
    # We look for rows where Element Name contains "PBP2a" or "MecC"
    cassette_coords = None
    with open(amr_file) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            elem_name = row.get('Element name', '').lower()
            elem_sym = row.get('Element symbol', '').lower()
            if 'pbp2a' in elem_name or 'meca' in elem_sym or 'mecc' in elem_name or 'mecc' in elem_sym:
                try:
                    contig = row['Contig id']
                    start = int(row['Start'])
                    stop = int(row['Stop'])
                    strand = row['Strand']
                    # Cassette usually starts slightly before mecA/mecC (at ccrB), but mecA/mecC is a good anchor
                    # For junction, we care about the start of the cassette. 
                    # Let's assume the cassette starts roughly 5kb upstream of mecA/mecC based on typical structure
                    # OR better: just grab the gene immediately upstream of this coordinate in the Bakta file.
                    cassette_coords = (contig, start, stop, strand)
                    break
                except:
                    continue
    
    if not cassette_coords:
        output_file.write(f"{acc}\t{group}\tNA\tNA\tNA\tNA\tNA\tNo mecA/mecC coords in AMR file\n")
        missing += 1
        continue
    
    contig, cass_start, cass_stop, strand = cassette_coords
    
    # 3. Find the Bakta annotation file to get the neighbor
    bakta_files = glob.glob(f'genomes/all_3807/annotations/{acc}*/*_genomic.tsv')
    bakta_files = [b for b in bakta_files if 'hypotheticals' not in b and 'inference' not in b]
    
    if not bakta_files:
        output_file.write(f"{acc}\t{group}\t{contig}\t{cass_start}\t{cass_stop}\tNA\tNA\tNo Bakta file\n")
        missing += 1
        continue
        
    bakta_file = bakta_files[0]
    
    # 4. Parse Bakta to find the gene immediately upstream of cass_start
    left_flank_gene = "NA"
    left_flank_prod = "NA"
    closest_dist = 9999999
    
    try:
        with open(bakta_file) as f:
            reader = csv.reader(f, delimiter='\t')
            for row in reader:
                if row[0].startswith('#'): continue
                if len(row) < 8: continue
                g_contig, g_start, g_stop, g_strand, g_locus, g_gene, g_prod = row[0], int(row[2]), int(row[3]), row[4], row[5], row[6], row[7]
                
                if g_contig == contig:
                    # We want the gene that ends BEFORE cass_start
                    if g_stop < cass_start:
                        dist = cass_start - g_stop
                        if dist < closest_dist:
                            closest_dist = dist
                            left_flank_gene = g_gene
                            left_flank_prod = g_prod
    except Exception as e:
        print(f"Error parsing Bakta for {acc}: {e}")
        
    notes = f"Dist to flank: {closest_dist}" if closest_dist < 9999999 else "No upstream gene found"
    
    output_file.write(f"{acc}\t{group}\t{contig}\t{cass_start}\t{cass_stop}\t{left_flank_gene}\t{left_flank_prod}\t{notes}\n")
    processed += 1

output_file.close()
print(f"Done. Processed: {processed}, Missing: {missing}")
print(f"Results saved to: results/junction_coordinates_v3.tsv")
