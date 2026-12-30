import csv, glob, os

# Target genomes (mecC + degraded list)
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

output_file = open('results/junction_coordinates_v2.tsv', 'w')
output_file.write("Genome\tGroup\tContig\tJunction_Start\tJunction_End\tLeft_Flank_Gene\tRight_Flank_Gene\tNotes\n")

processed = 0
missing = 0

all_genomes = glob.glob('genomes/all_3807/annotations/*/*_genomic.tsv')
all_genomes = [g for g in all_genomes if 'hypotheticals' not in g and 'inference' not in g]

print(f"Scanning {len(all_genomes)} files for target genomes...")

for ann_file in all_genomes:
    parts = ann_file.split('/')
    dir_name = parts[-2]
    acc = dir_name.split('_')[0] + '_' + dir_name.split('_')[1]
    
    if acc not in targets['mecC'] and acc not in targets['degraded_mrsa']:
        continue
    
    group = 'mecC' if acc in targets['mecC'] else 'Degraded_MRSA'
    
    try:
        genes = []
        with open(ann_file) as f:
            reader = csv.reader(f, delimiter='\t')
            for row in reader:
                if row[0].startswith('#'): continue
                if len(row) < 8: continue
                # Bakta: contig, type, start, stop, strand, locus, gene, product
                genes.append({
                    'contig': row[0], 'start': int(row[2]), 'stop': int(row[3]), 
                    'strand': row[4], 'locus': row[5], 'gene': row[6], 'product': row[7]
                })
        
        genes.sort(key=lambda x: x['start'])
        
        # Strategy: Find ccrB or mecA/mecC, then look at neighbors
        # We know ccrB is usually the left-most gene of the cassette (or near it)
        cassette_start_gene = None
        
        for g in genes:
            # Look for ccrB (recombinase) OR mecA/mecC (resistance)
            if 'ccrB' in g['gene'].lower() or 'ccrB' in g['product'].lower() or \
               'mecA' in g['gene'].lower() or 'mecC' in g['gene'].lower():
                cassette_start_gene = g
                break
        
        if cassette_start_gene:
            # Find the gene immediately BEFORE the cassette (Left Flank / orfX-L)
            idx = genes.index(cassette_start_gene)
            left_flank = genes[idx-1] if idx > 0 else None
            right_flank = cassette_start_gene # The first gene of the cassette
            
            # The junction is effectively between left_flank and right_flank
            j_start = left_flank['stop'] if left_flank else 'NA'
            j_end = right_flank['start']
            
            left_name = left_flank['gene'] if left_flank else 'NA'
            right_name = right_flank['gene']
            
            output_file.write(f"{acc}\t{group}\t{cassette_start_gene['contig']}\t{j_start}\t{j_end}\t{left_name}\t{right_name}\tJunction identified via cassette flank\n")
            processed += 1
        else:
            output_file.write(f"{acc}\t{group}\tNA\tNA\tNA\tNA\tNA\tNo cassette genes (ccr/mec) found in annotation\n")
            missing += 1
            
    except Exception as e:
        print(f"Error processing {acc}: {e}")
        missing += 1

output_file.close()
print(f"Done. Processed: {processed}, Missing: {missing}")
print(f"Results saved to: results/junction_coordinates_v2.tsv")
