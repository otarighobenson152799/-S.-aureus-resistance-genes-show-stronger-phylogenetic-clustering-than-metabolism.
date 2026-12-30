#!/bin/bash

echo "=========================================="
echo "🧬 ALIGNING 140 CORE GENES WITH MAFFT"
echo "=========================================="
echo ""

# Create output directory
mkdir -p results/core_gene_alignments

# Count total files
TOTAL=$(ls -1 results/core_gene_fastas/*.fasta | wc -l)
echo "📊 Found $TOTAL core gene FASTA files to align"
echo ""

# Align each gene
COUNT=0
for fasta in results/core_gene_fastas/*.fasta; do
    COUNT=$((COUNT + 1))
    gene_name=$(basename "$fasta" .fasta)
    output="results/core_gene_alignments/${gene_name}.aligned.fasta"
    
    echo "[$COUNT/$TOTAL] Aligning $gene_name..."
    
    # Run MAFFT with auto mode (balances speed and accuracy)
    mafft --auto --thread 4 "$fasta" > "$output" 2>/dev/null
    
    if [ $? -eq 0 ]; then
        echo "   ✅ Success"
    else
        echo "   ❌ Failed"
    fi
done

echo ""
echo "=========================================="
echo "✅ Alignment complete!"
echo "📁 Output directory: results/core_gene_alignments/"
echo "📊 Total aligned files: $(ls -1 results/core_gene_alignments/*.aligned.fasta 2>/dev/null | wc -l)"
echo "=========================================="
