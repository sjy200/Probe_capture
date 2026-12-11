#!/bin/bash
#SBATCH -p blade  # Slurm partition
#SBATCH -c 5  # Requested CPU cores
#SBATCH --mem=10G  # Requested memory
#SBATCH -J popgen_full_pipeline 
#SBATCH -o %j.log           
#SBATCH -e %j.err           

# =============================================================================
# Population diversity, PCA, ADMIXTURE, distance tree, fastStructure and FST
# =============================================================================

echo ">>> Analysis pipeline start at: `date`"

# 0. Paths and software environment
# Input paths and thread count
THREAD=10
VCF_FILE="$(realpath -m -- "${VCF_FILE:-target_supercontigs.vcf}")"
POP_MAP="$(realpath -m -- "${POP_MAP:-pop.map}")"
SAMPLE_RENAME_FILE="$(realpath -m -- "${SAMPLE_RENAME_FILE:-sample_map.txt}")"
RENAME_MAP="$(realpath -m -- "${RENAME_MAP:-pop_rename.map}")"
# Result directory layout
WORK_DIR=$(pwd)
DIV_DIR="${WORK_DIR}/01_Diversity"
PCA_DIR="${WORK_DIR}/02_PCA"
ADMIX_DIR="${WORK_DIR}/03_Admixture"
TREE_DIR="${WORK_DIR}/04_Tree"
FS_DIR="${WORK_DIR}/05_fastStructure"
FST_DIR="${WORK_DIR}/06_FST"

# Create result directories.
mkdir -p ${DIV_DIR} ${PCA_DIR} ${ADMIX_DIR} ${TREE_DIR} ${FS_DIR} ${FST_DIR}

# Load the software environment.
module load samtools/1.15.1
module load bcftools/1.21
module load vcftools/0.1.16
module load R
source "${CONDA_SH:?Set CONDA_SH to the path of conda.sh}"
conda activate "${POPGEN_CONDA_ENV:-popgen}"

echo ">>> Environment loaded."
# =============================================================================
# Part 1. Overall and per-population diversity: pi, Tajima's D, Ho, He and Fis.
# =============================================================================
echo ""
echo ">>> [Part 1] Starting Genetic Diversity Analysis (Global Mode)..."
cd ${DIV_DIR}

SUMMARY_FILE="${DIV_DIR}/Population_Diversity_Summary.xls"
mkdir -p "${DIV_DIR}/overall" "${DIV_DIR}/keep_files" "${DIV_DIR}/per_population"

# 1.1. Build population lists.
awk -v outdir="${DIV_DIR}/keep_files" '{print $1"\t"$1 > outdir"/"$2".keep"}' "${POP_MAP}"
awk '{print $2}' "${POP_MAP}" | sort | uniq > "${DIV_DIR}/pop.list"

# 1.2. Calculate overall diversity.
echo "   -> Processing Overall Population..."
vcftools --vcf "${VCF_FILE}" --site-pi --out "${DIV_DIR}/overall/all_population" 2>/dev/null
vcftools --vcf "${VCF_FILE}" --TajimaD 10000 --out "${DIV_DIR}/overall/all_population" 2>/dev/null
# Use VCFtools Hardy-Weinberg output to obtain site-level Ho and He.
vcftools --vcf "${VCF_FILE}" --hardy --out "${DIV_DIR}/overall/all_population" 2>/dev/null

# 1.3. Calculate diversity for each population.
echo "   -> Looping through sub-populations..."
while read pop; do
    [ "$pop" == "Overall" ] && continue
    POP_OUT_DIR="${DIV_DIR}/per_population/${pop}"
    mkdir -p "${POP_OUT_DIR}"
    KEEP_FILE="${DIV_DIR}/keep_files/${pop}.keep"

    vcftools --vcf "${VCF_FILE}" --keep "${KEEP_FILE}" --site-pi --out "${POP_OUT_DIR}/${pop}" 2>/dev/null
    vcftools --vcf "${VCF_FILE}" --keep "${KEEP_FILE}" --TajimaD 10000 --out "${POP_OUT_DIR}/${pop}" 2>/dev/null
    # Use the same Hardy-Weinberg output for each population.
    vcftools --vcf "${VCF_FILE}" --keep "${KEEP_FILE}" --hardy --out "${POP_OUT_DIR}/${pop}" 2>/dev/null
done < "${DIV_DIR}/pop.list"

# =============================================================================
# 1.4. Summarize Ho, He and pi with a common denominator across callable sites.
# =============================================================================

function calculate_summary() {
    local pop_name=$1; local hwe_file=$2; local D_file=$3; local pi_file=$4; local out_file=$5
    
    # Count individuals in the current population for the summary.
    local n_indv
    if [ "$pop_name" == "Overall" ]; then
        n_indv=$(cat "${POP_MAP}" | wc -l)
    else
        n_indv=$(wc -l < "${DIV_DIR}/keep_files/${pop_name}.keep")
    fi

    # Sum pi and count sites contributing to effective length.
    local pi_info=$(awk '
        BEGIN {sum_pi=0; L=0} 
        NR>1 {
            if ($3 != "NaN" && $3 != "-nan" && $3 != "") {
                sum_pi += $3; L++; 
            }
        } 
        END {print sum_pi"\t"L}' "${pi_file}")
        
    local sum_pi=$(echo "$pi_info" | cut -f1)
    local effective_L=$(echo "$pi_info" | cut -f2)

# Sum site-level Ho and He using the Hardy-Weinberg output.
    # Ho and He are the observed and expected heterozygote fractions, respectively.
    local h_info=$(awk -F '\t' '
        BEGIN {sum_ho=0; sum_he=0}
        NR>1 {
            # Read the observed HOM1/HET/HOM2 counts.
            split($3, obs, "/"); total_obs = obs[1] + obs[2] + obs[3];
            # Read the expected HOM1/HET/HOM2 counts.
            split($4, exp_vals, "/"); total_exp = exp_vals[1] + exp_vals[2] + exp_vals[3];
            
            if(total_obs > 0 && total_exp > 0) {
                sum_ho += (obs[2] / total_obs);
                sum_he += (exp_vals[2] / total_exp);
            }
        } 
        END {print sum_ho"\t"sum_he}' "${hwe_file}")

    local sum_ho=$(echo "$h_info" | cut -f1)
    local sum_he=$(echo "$h_info" | cut -f2)

    # Average the per-window Tajima's D.
    local tajima_d=$(awk '
        BEGIN {sum=0; cnt=0} 
        NR>1 {if($4 != "NaN" && $4 != "") {sum+=$4; cnt++}} 
        END {if(cnt>0) printf "%.6f", sum/cnt; else print "NA"}' "${D_file}")

    # Divide pi, Ho and He by the effective length.
    if [ "$effective_L" -gt 0 ]; then
        # Calculate the ratios in awk.
        local avg_pi=$(awk -v s="$sum_pi" -v l="$effective_L" 'BEGIN{printf "%.8f", s/l}')
        local avg_ho=$(awk -v s="$sum_ho" -v l="$effective_L" 'BEGIN{printf "%.8f", s/l}')
        local avg_he=$(awk -v s="$sum_he" -v l="$effective_L" 'BEGIN{printf "%.8f", s/l}')
        
        # Calculate overall Fis as (He - Ho) / He.
        local avg_fis=$(awk -v ho="$avg_ho" -v he="$avg_he" 'BEGIN{if(he>0) printf "%.6f", (he-ho)/he; else print "0"}')
    else
        local avg_pi="NA"; local avg_ho="NA"; local avg_he="NA"; local avg_fis="NA"
    fi

    # Write the summary row.
    echo -e "${pop_name}\t${n_indv}\t${avg_ho}\t${avg_he}\t${avg_fis}\t${tajima_d}\t${avg_pi}\t${effective_L}" >> "${out_file}"
}

# Generate the diversity summary.
# Write the table header.
echo -e "Population\tN_Indv\tAvg_Ho\tAvg_He\tAvg_Fis\tTajima_D\tAvg_Pi\tEffective_L" > "${SUMMARY_FILE}"

# Overall sample summary
calculate_summary "Overall" \
    "${DIV_DIR}/overall/all_population.hwe" \
    "${DIV_DIR}/overall/all_population.Tajima.D" \
    "${DIV_DIR}/overall/all_population.sites.pi" \
    "${SUMMARY_FILE}"

# Summaries by population
while read pop; do
    [ "$pop" == "Overall" ] && continue
    calculate_summary "$pop" \
        "${DIV_DIR}/per_population/${pop}/${pop}.hwe" \
        "${DIV_DIR}/per_population/${pop}/${pop}.Tajima.D" \
        "${DIV_DIR}/per_population/${pop}/${pop}.sites.pi" \
        "${SUMMARY_FILE}"
done < "${DIV_DIR}/pop.list"

echo ">>> Genetic Diversity Analysis Finished. Results in ${SUMMARY_FILE}"

# =============================================================================
# Part 2. PCA with PLINK and GCTA, without LD pruning.
# =============================================================================
echo ""
echo ">>> [Part 2] Starting PCA Analysis without LD pruning..."
cd "$PCA_DIR" || exit 1

# 2.0. Filter SNPs.
echo "   -> Step 2.0: Filtering SNPs with VCFtools..."

vcftools --vcf "$VCF_FILE" \
        --remove-indels \
        --remove-filtered-all \
        --maf 0.05 \
        --max-missing 0.8 \
        --min-alleles 2 \
        --max-alleles 2 \
        --recode --recode-INFO-all \
        --out SNPs_stringent \
        2> vcftools_filter.log

if [ ! -s SNPs_stringent.recode.vcf ]; then
    echo "ERROR: SNPs_stringent.recode.vcf was not generated."
    exit 1
fi

# 2.1. Remove duplicate records and assign SNP IDs.
echo "   -> Step 2.1: Removing duplicate records and assigning SNP IDs..."

bcftools norm -d all \
        SNPs_stringent.recode.vcf \
        -Ov -o target_cds_clean.vcf || exit 1

bcftools annotate \
        --set-id +'%CHROM:%POS' \
        target_cds_clean.vcf \
        -Ov -o target_cds_final.vcf || exit 1

# 2.2. Convert VCF to PLINK binary format.
echo "   -> Step 2.2: Converting VCF to BED..."

plink --vcf target_cds_final.vcf \
      --double-id --allow-extra-chr \
      --make-bed \
      --out QC1_pruned || exit 1

# 2.3. Report the retained SNP count.
echo "   -> Step 2.3: Counting SNPs after quality control..."

echo "   -> SNPs after VCF filtering and duplicate removal: $(wc -l < QC1_pruned.bim)"
plink --bfile QC1_pruned \
      --allow-extra-chr \
      --recode vcf-iid \
      --out QC1_pruned
	  
# 2.4. Calculate the genomic relationship matrix.
echo "   -> Step 2.4: Calculating GRM..."

plink --bfile QC1_pruned \
      --allow-extra-chr \
      --make-grm-bin \
      --thread-num $THREAD \
      --out SNP.filter.pruned.grm || exit 1


# 2.5. Run PCA.
echo "   -> Step 2.5: Running PCA..."

gcta64 --grm SNP.filter.pruned.grm \
       --pca 4 \
       --out SNP.filter.pruned.pca \
       --thread-num "$THREAD" || exit 1

echo ">>> PCA analysis completed."
# =============================================================================
# Part 3. Estimate population structure with ADMIXTURE.
# =============================================================================
echo ""
echo ">>> [Part 3] Starting Admixture Analysis..."
cd $ADMIX_DIR

# Link the QC1_pruned dataset from the PCA output.
ln -sf ${PCA_DIR}/QC1_pruned.bed .
ln -sf ${PCA_DIR}/QC1_pruned.bim .
ln -sf ${PCA_DIR}/QC1_pruned.fam .
cp QC1_pruned.bim QC1_pruned.bim.bak

# Replace chromosome labels with 1 in the local BIM file.
# Use a numeric chromosome label for ADMIXTURE.
awk '{$1=1; print $0}' QC1_pruned.bim > QC1_pruned.bim.tmp && mv QC1_pruned.bim.tmp QC1_pruned.bim
for K in {1..10}; do
    echo "      Running Admixture K=$K ..."
    # Use QC1_pruned.bed as the ADMIXTURE input.
    admixture --cv QC1_pruned.bed "$K" -j$THREAD > log${K}.out 2>&1
done

grep -hP "CV error \(K=(\d+)\): ([\d\.]+)" log*.out | sed -E 's/CV error \(K=([0-9]+)\): ([0-9.]+)/K=\1 \t CV_Error=\2/' | sort -nk1 > cv_error_summary.txt

# =============================================================================
# Part 4. Estimate a distance tree with VCF2Dis, without LD pruning.
# =============================================================================
echo ""
echo ">>> [Part 4] Starting VCF2Dis Analysis..."
cd $TREE_DIR
# Apply the configured sample renaming to the full VCF.
bcftools reheader -s $SAMPLE_RENAME_FILE -o populations.snps.rename.vcf $VCF_FILE
VCF2Dis -InPut populations.snps.rename.vcf -OutPut p_distance.mat -InSampleGroup $RENAME_MAP -TreeMethod 1 > vcf2dis.log 2>&1

# =============================================================================
# Part 5. Estimate population structure with fastStructure.
# =============================================================================
echo ""
echo ">>> [Part 5] Starting fastStructure Analysis..."
conda activate fastStructure
cd $FS_DIR

# Link the QC1_pruned dataset from the PCA output.
ln -sf ${PCA_DIR}/QC1_pruned.bed .
ln -sf ${PCA_DIR}/QC1_pruned.bim .
ln -sf ${PCA_DIR}/QC1_pruned.fam .

FS_HOME="${FASTSTRUCTURE_HOME:?Set FASTSTRUCTURE_HOME to the fastStructure program directory}"
for K in {1..10}; do
    # Use QC1_pruned as the input prefix.
    python2 ${FS_HOME}/structure.py -K ${K} --input=QC1_pruned --output=QC1_pruned_output --cv=5 --format=bed > fs_k${K}.log 2>&1 || true
done
# Use QC1_pruned_output as the result prefix.
python2 ${FS_HOME}/chooseK.py --input=QC1_pruned_output > best_k_summary.txt || true
conda deactivate
# =============================================================================
# Part 6. Estimate pairwise population FST.
# =============================================================================
echo ""
echo ">>> [Part 6] Starting Pairwise FST Calculation..."
cd $FST_DIR
mkdir -p pairwise_results
> all_pairwise_fst_summary.txt  # Reset the previous summary file.

pops=($(cat ${DIV_DIR}/pop.list))
NUM_POPS=${#pops[@]}

for ((i=0; i<$NUM_POPS; i++)); do
    for ((j=i+1; j<$NUM_POPS; j++)); do
        pop1=${pops[i]}
        pop2=${pops[j]}
        echo "   -> Calculating FST: $pop1 vs $pop2"
        
        OUT_PREFIX="pairwise_results/${pop1}_vs_${pop2}"
        
        # Run VCFtools with visible diagnostics.
        vcftools --vcf target_cds_final.vcf \
            --weir-fst-pop ${DIV_DIR}/keep_files/${pop1}.keep \
            --weir-fst-pop ${DIV_DIR}/keep_files/${pop2}.keep \
            --out $OUT_PREFIX

        # Summarize per-site values in awk.
        # Skip records whose FST is -nan.
        # Set negative estimates to zero for this summary.
        # Sum the retained per-site values.
        awk 'NR>1 && $3 != "-nan" { 
                val = $3; 
                if (val < 0) val = 0; 
                total += val; 
                count++ 
             } 
             END { 
                if (count > 0) 
                    printf "Pair: %s vs %s\tMean_FST: %.6f\tValid_SNPs: %d\n", "'$pop1'", "'$pop2'", total/count, count; 
                else 
                    printf "Pair: %s vs %s\tMean_FST: NA\tValid_SNPs: 0\n", "'$pop1'", "'$pop2'";
             }' ${OUT_PREFIX}.weir.fst >> all_pairwise_fst_summary.txt
    done
done

# =============================================================================
echo ""
echo "============================================================================="
echo ">>> Full pipeline finished at: `date`"
echo ">>> Final Diversity Summary: ${SUMMARY_FILE}"
echo ">>> Final FST Summary: ${FST_DIR}/all_pairwise_fst_summary.txt"
echo "============================================================================="