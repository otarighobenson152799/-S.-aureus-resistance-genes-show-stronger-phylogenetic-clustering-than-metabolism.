#!/bin/bash

# List of genomes and their coordinates (from previous step)
# Format: Accession Contig LeftFlankEnd MecCStart
declare -A coords
coords["GCF_039622745.1"]="NZ_CP155063.1 34342 34661"
coords["GCF_039622675.1"]="NZ_CP155062.1 34412 34731"
coords["GCF_984572965.1"]="NZ_OZ475185.1 33895 34214"
coords["GCF_965641745.1"]="NZ_OZ282465.1 33896 34215"
coords["GCF_003030085.1"]="NZ_CP028165.1 1561039 1561358"
coords["GCF_900635255.1"]="NZ_LR134084.1 33902 34221"
coords["GCF_000237265.1"]="NC_017349.1 34420 34739"
coords["GCF_982303325.1"]="NZ_OZ540800.1 35312 35631"
coords["GCF_982303505.1"]="NZ_OZ540801.1 35312 35631"

output_fasta="results/mecC_spacer_319bp.fna"
> $output_fasta

for acc in "${!coords[@]}"; do
    read contig left_end mec_start <<< "${coords[$acc]}"
    
    # Calculate spacer start (left_end + 1) and end (mec_start - 1)
    # samtools uses 1-based inclusive coordinates
    spacer_start=$((left_end + 1))
    spacer_end=$((mec_start - 1))
    
    # Find the genome FASTA file
    fna_file=$(ls ./genomes/flat_fna/${acc}*.fna | head -1)
    
    if [ -f "$fna_file" ]; then
        echo "Extracting spacer for $acc..."
        samtools faidx "$fna_file" "${contig}:${spacer_start}-${spacer_end}" >> $output_fasta
        # Rename the header to just the accession
        sed -i "s/>.* />${acc} /" $output_fasta
    else
        echo "FASTA not found for $acc"
    fi
done

echo "Extraction complete. Aligning..."
mafft --auto $output_fasta > results/mecC_spacer_aligned.fna
echo "Alignment saved to results/mecC_spacer_aligned.fna"
