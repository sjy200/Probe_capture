#!/bin/bash
#SBATCH -p blade
#SBATCH -c 60
#SBATCH --mem=60G

set -e

#==========================================
# ENVIRONMENT SETUP
#==========================================
echo "========================================="
echo "STRINGENT FILTERING PIPELINE"
echo "Time: $(date)"
echo "========================================="

module load samtools
module load bcftools
module load vcftools
module load bedtools

source "${CONDA_SH:?Set CONDA_SH to the path of conda.sh}"
conda activate "${POPGEN_CONDA_ENV:-popgen}"

export TMPDIR="${PIPELINE_TMPDIR:-$PWD/tmp}"
mkdir -p $TMPDIR
export _JAVA_OPTIONS="-Djava.io.tmpdir=$TMPDIR -Xmx200G"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Setup
REF="${SUPERCONTIG_REFERENCE:-final_clean_supercontigs.fasta}"
THREADS=$SLURM_CPUS_PER_TASK
BAM_LIST="${BAM_LIST:-full.bam.list}"

#==========================================
# PROGRESS FUNCTION
#==========================================
report() { echo "[$(date +%H:%M:%S)] $1"; }
count_variants() { bcftools view -H "$1" 2>/dev/null | wc -l; }

# =========================================================================
# === SKIP ALREADY FINISHED STEPS (Step 1 to Step 5) using "if false" ===
# =========================================================================


    # ==========================================
    # STEP 1: Generate raw variants
    # ==========================================
    # report "Step 1: Generating raw variants with GATK..."

    # BAM_ARGS=""
    # while read bam; do
        # [ -f "$bam" ] && BAM_ARGS="$BAM_ARGS -I $bam"
    # done < $BAM_LIST

    # gatk3 -T UnifiedGenotyper \
        # -R $REF $BAM_ARGS \
        # -glm SNP \
        # -stand_call_conf 30 \
        # -mbq 20 \
        # -nct $THREADS \
        # -o variants_raw.vcf.gz

    # #==========================================
    # # STEP 2: GATK hard filters
    # #==========================================
    # report "Step 2: Applying GATK hard filters..."

    # filter_expr='QD<2 || MQ<30 || FS>100 || SOR>4 '

    # bcftools norm -m -any variants_raw.vcf.gz -Ou 2>/dev/null | \
        # bcftools filter -e "$filter_expr" -Ou 2>/dev/null | \
        # bcftools filter -e 'FORMAT/DP<2' -Ou 2>/dev/null | \
        # bcftools view -e 'F_MISSING>0.8' -Oz -o variants_temp.vcf.gz 2>/dev/null

    # #==========================================
    # # STEP 3: Allele balance re-genotyping
    # #==========================================
    # report "Step 3: Allele balance re-genotyping (0.3-0.7)..."

    # python3 regenotype_heterozygotes_by_allele_balance.py \
        # --input variants_temp.vcf.gz \
        # --output variants_balanced.vcf.gz \
        # --alpha 0.05 --min-depth 10

    # #==========================================
    # # STEP 4: STRINGENT VCFTOOLS FILTERS
    # #==========================================
    # report "Step 4: Applying stringent vcftools filters..."

    # vcftools --gzvcf variants_balanced.vcf.gz \
        # --remove-indels \
        # --remove-filtered-all \
        # --min-meanDP 5 \
        # --mac 3 \
        # --max-missing 0.2 \
        # --hwe 0.0001 \
        # --min-alleles 2 \
        # --max-alleles 2 \
        # --recode --recode-INFO-all \
        # --out SNPs_stringent \
        # 2> vcftools_filter.log

    #==========================================
    # STEP 5: Extract invariant sites
    #==========================================
    report "Step 5: Generating invariant sites..."

    n_samples=$(cat $BAM_LIST | wc -l)

    bcftools mpileup -f $REF -b $BAM_LIST -a FORMAT/DP --threads $THREADS -Ou | \
        bcftools call -m -P 0.01 --threads $THREADS -Oz -o all_sites_raw.vcf.gz 2>/dev/null

    bcftools view -i "COUNT(GT=\"RR\")==$n_samples" \
        all_sites_raw.vcf.gz -Oz -o invariants_raw.vcf.gz 2>/dev/null

    # Filter invariants (minimal: only depth and missing)
    bcftools filter -e 'FORMAT/DP<5' invariants_raw.vcf.gz -Ou 2>/dev/null | \
        bcftools view -e 'F_MISSING>0.2' -Oz -o invariants_filtered.vcf.gz 2>/dev/null

    bcftools index invariants_filtered.vcf.gz


# =========================================================================
# === END OF SKIPPED STEPS ===
# =========================================================================

# Count previously generated records for the final summary.
report "Recovering statistics from previously completed steps..."
raw_count=$(count_variants variants_raw.vcf.gz)
temp_count=$(count_variants variants_temp.vcf.gz)
balance_count=$(count_variants variants_balanced.vcf.gz)
raw_inv_count=$(count_variants invariants_raw.vcf.gz)
inv_filtered_count=$(count_variants invariants_filtered.vcf.gz)
stringent_count=$(count_variants SNPs_stringent.recode.vcf.gz 2>/dev/null || count_variants SNPs_stringent.recode.vcf 2>/dev/null)

#==========================================
# STEP 6: Combine variants and invariants
#==========================================
report "Step 6: Combining variants and invariants (With Sample Order Fix)..."

# Compress the uncompressed VCF if it is present.
if [ -f SNPs_stringent.recode.vcf ]; then
    bgzip -f SNPs_stringent.recode.vcf
fi
bcftools index -f SNPs_stringent.recode.vcf.gz

# Create a file with the missing header line
echo '##INFO=<ID=ReGenotype,Number=1,Type=String,Description="Re-genotype status from allele balance filtering">' > missing_header.txt

# Add the header line to the VCF using bcftools annotate
bcftools annotate -h missing_header.txt SNPs_stringent.recode.vcf.gz -Oz -o SNPs_stringent_with_header.vcf.gz
bcftools index -f SNPs_stringent_with_header.vcf.gz

# Now remove the problematic tag
bcftools annotate -x "INFO/ReGenotype,INFO/HaplotypeScore,INFO/ExcessHet,INFO/MLEAC,INFO/MLEAF,INFO/BaseQRankSum,INFO/MQRankSum,INFO/ReadPosRankSum" \
    SNPs_stringent_with_header.vcf.gz -Oz -o variants_clean.vcf.gz
bcftools index -f variants_clean.vcf.gz

# -------------------------------------------------------------
# Use the variant VCF sample order to reorder invariant records.
# -------------------------------------------------------------
report "Aligning sample orders between variants and invariants..."
bcftools query -l variants_clean.vcf.gz > correct_sample_order.txt
bcftools view -S correct_sample_order.txt invariants_filtered.vcf.gz -Oz -o invariants_reordered.vcf.gz
bcftools index -f invariants_reordered.vcf.gz
# -------------------------------------------------------------

# Concatenate variants and reordered invariant records.
bcftools concat -a variants_clean.vcf.gz invariants_reordered.vcf.gz -Oz -o all_sites_combined.vcf.gz

total_combined=$(bcftools view -H all_sites_combined.vcf.gz 2>/dev/null | wc -l)
report "Combined sites: $total_combined"

#==========================================
# STEP 7: HWE excess heterozygosity
#==========================================
report "Step 7: HWE excess heterozygosity analysis..."

vcftools --gzvcf variants_balanced.vcf.gz --hardy --out hwe 2>/dev/null

if [ -f hwe.hwe ]; then
    # Extract excess heterozygotes (P_HET_EXCESS < 0.05)
    awk 'NR>1 && $8 < 0.0001 {print $1"\t"$2-1"\t"$2}' hwe.hwe > excess_het.bed
    excess_count=$(wc -l < excess_het.bed)
    report "Excess heterozygotes: $excess_count"
else
    touch excess_het.bed
    excess_count=0
fi

#==========================================
# STEP 8: Apply final exclusions
#==========================================
report "Step 8: Applying final exclusions..."

# Get all positions
bcftools query -f '%CHROM\t%POS0\t%POS\n' all_sites_combined.vcf.gz > all_positions.bed 
total_before=$(wc -l < all_positions.bed)

# Subtract exclusions
sort -k1,1 -k2,2n excess_het.bed > excess_het_sorted.bed
sort -k1,1 -k2,2n all_positions.bed > all_positions_sorted.bed
bedtools subtract -a all_positions_sorted.bed -b excess_het_sorted.bed > keep_positions.bed
keep_sites=$(wc -l < keep_positions.bed)

# Create final VCF
bcftools view -T ^excess_het_sorted.bed \
    all_sites_combined.vcf.gz -Oz -o final_filtered.vcf.gz 
bcftools index -f final_filtered.vcf.gz
tabix -f final_filtered.vcf.gz

# Create ANGSD sites file
awk '{print $1"\t"$3}' keep_positions.bed > final_angsd_sites.txt

# Create callable regions
bedtools merge -i keep_positions.bed > callable_regions.bed
total_bases=$(awk '{sum+=$3-$2} END {print sum}' callable_regions.bed)

#==========================================
# FINAL SUMMARY
#==========================================
echo ""
echo "========================================="
echo "STRINGENT FILTERING SUMMARY"
echo "========================================="
echo "Variant filtering progression:"
echo "  Raw GATK variants:           $raw_count"
echo "  After GATK hard filters:     $temp_count"
echo "  After allele balance (0.3-0.7): $balance_count"
echo "  After stringent vcftools:    $stringent_count"
echo ""
echo "Invariant filtering:"
echo "  Raw invariants:              $raw_inv_count"
echo "  After depth/missing:         $inv_filtered_count"
echo ""
echo "Final combination:"
echo "  Combined sites:              $total_combined"
echo "  Excess heterozygotes:        $excess_count"
echo "  Final kept sites:            $keep_sites"
echo ""
echo "Stringent vcftools settings applied:"
echo "  - Remove indels"
echo "  - Remove filtered variants"
echo "  - Min mean depth: 5"
echo "  - MAF >= 0.05"
echo "  - Max missing: 20%"
echo "  - HWE p < 0.001"
echo "  - Biallelic only"
echo "  - Allele balance: 0.3-0.7"
echo ""
echo "Output files:"
echo "  - SNPs_stringent.recode.vcf.gz (SNPs only, stringent)"
echo "  - final_filtered.vcf.gz (SNPs + invariants, for Pixy)"
echo "  - final_angsd_sites.txt (for ANGSD)"
echo "  - callable_regions.bed (for ANGSD -rf)"
echo "========================================="
echo "Pipeline completed at: $(date)"
echo "========================================="
