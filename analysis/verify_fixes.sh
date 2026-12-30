#!/bin/bash
echo "=========================================="
echo "🔍 VERIFYING YOUR 3 RECENT FIXES"
echo "=========================================="
echo ""

# ---------------------------------------------------------
# FIX 1: Option D (genome_id extraction in gene_data_fixed.csv)
# ---------------------------------------------------------
echo "1️⃣  Checking Option D Fix (gene_data_fixed.csv)..."
if [ -f "results/panaroo_strict_4threads/gene_data_fixed.csv" ]; then
    # Check if 'genome_id' column exists and count unique values
    UNIQUE_GENOMES=$(tail -n +2 results/panaroo_strict_4threads/gene_data_fixed.csv | cut -d',' -f2 | sort -u | wc -l)
    SAMPLE_IDS=$(tail -n +2 results/panaroo_strict_4threads/gene_data_fixed.csv | cut -d',' -f2 | sort -u | head -n 3 | tr '\n' ' ')
    
    if [ "$UNIQUE_GENOMES" -ge 3690 ]; then
        echo "   ✅ PASS: Found $UNIQUE_GENOMES unique genome IDs."
        echo "   📝 Sample IDs: $SAMPLE_IDS"
    else
        echo "   ❌ FAIL: Only found $UNIQUE_GENOMES unique genome IDs (Expected ~3699)."
        echo "   ⚠️  The Path().stem fix did not work correctly."
    fi
else
    echo "   ❌ FAIL: gene_data_fixed.csv not found."
fi
echo ""

# ---------------------------------------------------------
# FIX 2: Extract the 9 MecC genomes
# ---------------------------------------------------------
echo "2️⃣  Checking MecC Genome Extraction..."
# Look for common files you might have created, or check the blast hits
if [ -f "results/sccmec_automated/01_detection/mec_blastp_hits.tsv" ]; then
    # Count lines containing mecC (case-insensitive)
    MECC_COUNT=$(grep -i "mecc" results/sccmec_automated/01_detection/mec_blastp_hits.tsv | cut -f1 | sort -u | wc -l)
    echo "   ℹ️  Found $MECC_COUNT unique genomes with MecC hits in blastp file."
    
    # Check if you saved them to a specific list
    if [ -f "mecC_genomes.txt" ] || [ -f "results/mecC_genomes.txt" ]; then
        LIST_COUNT=$(wc -l < $(find . -name "mecC_genomes.txt" | head -n1))
        echo "   ✅ PASS: Found MecC genome list with $LIST_COUNT entries."
    else
        echo "   ⚠️  NOTE: No dedicated 'mecC_genomes.txt' file found, but hits exist in the TSV."
    fi
else
    echo "   ❌ FAIL: mec_blastp_hits.tsv not found."
fi
echo ""

# ---------------------------------------------------------
# FIX 3: Extract 140 core-gene DNA sequences
# ---------------------------------------------------------
echo "3️⃣  Checking Core Gene FASTA Extraction..."
if [ -d "results/core_gene_fastas" ]; then
    FASTA_COUNT=$(ls -1 results/core_gene_fastas/*.fasta 2>/dev/null | wc -l)
    
    if [ "$FASTA_COUNT" -ge 130 ] && [ "$FASTA_COUNT" -le 150 ]; then
        echo "   ✅ PASS: Found $FASTA_COUNT core gene FASTA files (Expected ~140)."
        
        # Check the inside of one file
        SAMPLE_FILE=$(ls results/core_gene_fastas/*.fasta | head -n 1)
        SEQ_COUNT=$(grep -c "^>" "$SAMPLE_FILE")
        echo "   📝 Sample check: $(basename $SAMPLE_FILE) contains $SEQ_COUNT sequences."
        
        # Check if headers look like genome IDs (GCA_/GCF_) and not file paths
        BAD_HEADERS=$(grep "^>" "$SAMPLE_FILE" | grep -c "/" || true)
        if [ "$BAD_HEADERS" -eq 0 ]; then
            echo "   ✅ PASS: FASTA headers are clean genome IDs (no file paths)."
        else
            echo "   ⚠️  WARNING: FASTA headers still contain file paths (e.g., '/path/to/...')."
        fi
    else
        echo "   ❌ FAIL: Found $FASTA_COUNT FASTA files (Expected ~140)."
    fi
else
    echo "   ❌ FAIL: results/core_gene_fastas directory not found."
fi
echo ""
echo "=========================================="
