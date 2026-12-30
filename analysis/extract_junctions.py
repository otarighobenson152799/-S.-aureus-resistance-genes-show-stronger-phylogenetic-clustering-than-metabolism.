import csv, glob, os

# Define target groups
targets = {
    'mecC': [
        'GCF_039622745.1', 'GCF_039622675.1', 'GCF_984572965.1', 
        'GCF_965641745.1', 'GCF_003030085.1', 'GCF_900635255.1', 
        'GCF_000237265.1', 'GCF_982303325.1', 'GCF_982303505.1'
    ],
    'mecA_representative': [
        'GCF_000237265.1', # Placeholder - we will dynamically pick top STs later if needed
        # For now, let's just process ALL genomes that have SCCmec annotations or are in our list
    ],
    'degraded_mrsa': [] # We will load this from your H5 list
}

# Load degraded MRSA list if it exists
if os.path.exists('results/degraded_mrsa_no_blaZ.txt'):
    with open('results/degraded_mrsa_no_blaZ.txt') as f:
        targets['degraded_mrsa'] = [line.strip().split()[0] for line in f if line.strip()]

output_file = open('results/junction_coordinates.tsv', 'w')
output_file.write("Genome\tGroup\tContig\torfX_Start\torfX_End\tStrand\tUpstream_Gene\tDownstream_Gene\tNotes\n")

processed = 0
missing = 0

# Process all genomes in flat_fna to be comprehensive
all_genomes = glob.glob('genomes/all_3807/annotations/*/*_genomic.tsv')
# Filter out hypotheticals/inference files
all_genomes = [g for g in all_genomes if 'hypotheticals' not in g and 'inference' not in g]

print(f"Scanning {len(all_genomes)} annotation files...")

for ann_file in all_genomes:
    # Extract accession from path
    parts = ann_file.split('/')
    dir_name = parts[-2]
    acc = dir_name.split('_')[0] + '_' + dir_name.split('_')[1] # Reconstruct GCF/GCA
    
    # Determine group
    group = 'Other'
    if acc in targets['mecC']: group = 'mecC'
    elif acc in targets['degraded_mrsa']: group = 'Degraded_MRSA'
    # You can add logic here to tag specific STs if needed
    
    # We will process EVERY genome to find orfX, regardless of group, for a full map
    # But let's focus on the ones we care about first to save time if list is huge
    # Actually, let's just do the specific lists + a random sample of others if needed.
    # For now, let's just process the specific targets to ensure speed.
    if acc not in targets['mecC'] and acc not in targets['degraded_mrsa']:
        continue 

    try:
        genes = []
        with open(ann_file) as f:
            reader = csv.reader(f, delimiter='\t')
            for row in reader:
                if row[0].startswith('#'): continue
                if len(row) < 8: continue
                # Bakta format: contig, type, start, stop, strand, locus, gene, product...
                contig, start, stop, strand, locus, gene, product = row[0], int(row[2]), int(row[3]), row[4], row[5], row[6], row[7]
                genes.append({
                    'contig': contig, 'start': start, 'stop': stop, 'strand': strand,
                    'locus': locus, 'gene': gene, 'product': product
                })
        
        # Find orfX
        orfX = None
        upstream = None
        downstream = None
        
        # Sort genes by start position on the contig
        genes.sort(key=lambda x: x['start'])
        
        for i, g in enumerate(genes):
            if g['gene'] == 'orfX' or 'orfX' in g['product'].lower():
                orfX = g
                if i > 0: upstream = genes[i-1]
                if i < len(genes)-1: downstream = genes[i+1]
                break
        
        if orfX:
            output_file.write(f"{acc}\t{group}\t{orfX['contig']}\t{orfX['start']}\t{orfX['stop']}\t{orfX['strand']}\t{upstream['gene'] if upstream else 'NA'}\t{downstream['gene'] if downstream else 'NA'}\tIntact orfX\n")
            processed += 1
        else:
            # Check for split orfX or missing
            # Look for genes near the typical SCCmec insertion site (often near dnaA/oriC)
            # For now, just mark as missing
            output_file.write(f"{acc}\t{group}\tNA\tNA\tNA\tNA\tNA\tNA\torfX NOT FOUND in annotation\n")
            missing += 1
            
    except Exception as e:
        print(f"Error processing {acc}: {e}")
        missing += 1

output_file.close()
print(f"Done. Processed: {processed}, Missing orfX: {missing}")
print(f"Results saved to: results/junction_coordinates.tsv")
