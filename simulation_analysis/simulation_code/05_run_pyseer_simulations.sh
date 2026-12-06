#!/bin/bash
# =============================================================================
#  05_run_pyseer_simulations.sh
#  Run pyseer on the simulated phenotypes (power and null) under the 13
#  population structure correction methods, then compile one results table.
#
#  Inputs: the phenotype files written by
#    02_simulate_phenotypes_set1_AF.sh      (Set 1 power)
#    03_simulate_phenotypes_set2_AF_x_HI.sh (Set 2 power)
#    04_simulate_phenotypes_null.sh         (Set 1 and Set 2 null)
#  and the kinship/distance files produced by the GBS GWAS pipeline
#  (https://github.com/Leacavalli/GBS-GWAS-pipeline). Paths are those of the
#  FASSE cluster run.
#
#  Run from inside <OUTDIR>/03_phenotype_files of one simulation set, one step
#  at a time, waiting for the SLURM jobs of a step to finish before the next:
#
#    bash 05_run_pyseer_simulations.sh <set1|set2> vcf        # 1. one-SNP VCF per SNP folder
#    bash 05_run_pyseer_simulations.sh <set1|set2> filter     # 2. CC/SC-filtered phenotype files (SLURM)
#    bash 05_run_pyseer_simulations.sh <set1|set2> pyseer     # 3. pyseer x 13 methods (SLURM)
#    bash 05_run_pyseer_simulations.sh <set1|set2> summarise  # 4. compile sim_GWAS_results.txt
#
#  Folder layouts (from scripts 02-04):
#    set1 : freq_XXpct/<VID>/ratio_*/sim_NNN.pheno          (Set 1 power and null)
#    set2 : freq_XXpct/hi_XX_YY/<VID>/ratio_*/sim_NNN.pheno (Set 2 power and null)
#  Null runs use a single ratio_null folder; their ratio column reads "ratio_null".
# =============================================================================

SET="$1"
STEP="$2"

case "$SET" in
    set1) SNP_DEPTH=2 ;;   # freq/VID
    set2) SNP_DEPTH=3 ;;   # freq/HI/VID
    *) echo "Usage: bash $0 <set1|set2> <vcf|filter|pyseer|summarise>"; exit 1 ;;
esac

# Glob patterns for SNP folders and phenotype files at this depth
if [ "$SET" = "set1" ]; then
    SNP_DIRS=( */*/ )
    PHENO_FILES=( */*/*/sim_*[0-9].pheno )
    RESULT_FILES=( */*/*/*.txt )
else
    SNP_DIRS=( */*/*/ )
    PHENO_FILES=( */*/*/*/sim_*[0-9].pheno )
    RESULT_FILES=( */*/*/*/*.txt )
fi

case "$STEP" in

# -----------------------------------------------------------------------------
vcf)
# Creating VCF files

VCF_IN="/n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/11.SNIPPY_MULTI/merged.vcf"

for dir in "${SNP_DIRS[@]}"; do
    base=$(basename "$dir")
    pos=$(echo "$base" | cut -d'_' -f2)
    ref=$(echo "$base" | cut -d'_' -f3)
    alt=$(echo "$base" | cut -d'_' -f4)

    awk -v pos="$pos" -v ref="$ref" -v alt="$alt" \
        'BEGIN{OFS="\t"} /^#/ || ($2 == pos && $4 == ref && $5 == alt)' \
        "$VCF_IN" > "${dir}SNP.vcf"
done
;;

# -----------------------------------------------------------------------------
filter)
# Make phenotype files for pop structure correction with CC and SC

cat > filter_samples.sh << 'EOF'
#!/bin/bash
#SBATCH -p fasse
#SBATCH -c 1
#SBATCH -t 0-1:00
#SBATCH --mem=8000

CC_SAMPLES="/n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.5.CC/phenotypes_filtered_CC.txt"
SC_SAMPLES="/n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/Files/phenotypes_filtered_SC.txt"
CC_LIST=$(tail -n +2 "$CC_SAMPLES" | awk '{print $1}')
SC_LIST=$(tail -n +2 "$SC_SAMPLES" | awk '{print $1}')

noext="${PHENO_FILE%.pheno}"
header=$(head -1 "$PHENO_FILE")

# Filtered CC
echo "$header" > "${noext}_filteredCC.pheno"
while IFS= read -r sample; do
    grep -P "^${sample}\t" "$PHENO_FILE" >> "${noext}_filteredCC.pheno"
done <<< "$CC_LIST"

# Filtered SC
echo "$header" > "${noext}_filteredSC.pheno"
while IFS= read -r sample; do
    grep -P "^${sample}\t" "$PHENO_FILE" >> "${noext}_filteredSC.pheno"
done <<< "$SC_LIST"
EOF

for file in "${PHENO_FILES[@]}"; do
    sbatch --export=ALL,PHENO_FILE="$file" filter_samples.sh
done
;;

# -----------------------------------------------------------------------------
pyseer)
# Running Pyseer

cat > run_pyseer.sh << 'EOF'
#!/bin/bash
#SBATCH -p fasse
#SBATCH -c 1
#SBATCH -t 0-12:00
#SBATCH --mem=100000

file=$PHENO_FILE
level2=$(echo "$file" | cut -d'/' -f1-"$SNP_DEPTH")   # SNP folder holding SNP.vcf
noext="${file%.pheno}"

# No pop structure correction
pyseer --min-af 0.05 --max-af 0.95 --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --no-distances > ${noext}_nocorrection.txt
# Fastree SP
pyseer --min-af 0.05 --max-af 0.95 --lmm --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --similarity /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.2.Fasttree_SP_LMM/EOD_LOD_VLOD_CDC_FastTree_SP_K.tsv > ${noext}_FasttreeSP.txt
# Fastree DP FEM
pyseer --min-af 0.05 --max-af 0.95 --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --distances /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/12.Phylogeny/12.1.FastTree_DP/EOD_LOD_VLOD_CDC_FastTree_DP_K.tsv > ${noext}_FasttreeDP_FEM.txt
# Fastree DP LMM
pyseer --min-af 0.05 --max-af 0.95 --lmm --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --similarity /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/12.Phylogeny/12.1.FastTree_DP/EOD_LOD_VLOD_CDC_FastTree_DP_K.tsv > ${noext}_FasttreeDP_LMM.txt
# Fastree DP LMM - Recombination
pyseer --min-af 0.05 --max-af 0.95 --lmm --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --similarity /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/16.Gubbins/Fulltree_nostarttree/PYSEER/full_gubbins_tree_K.tsv > ${noext}_FasttreeDP_LMM_Gubbins.txt
# Mash Dist
pyseer --min-af 0.05 --max-af 0.95 --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --distances /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.3.Mash/mash.tsv > ${noext}_Mash.txt
# SC
pyseer --min-af 0.05 --max-af 0.95 --phenotypes ${noext}_filteredSC.pheno --phenotype-column phenotype --vcf $level2/SNP.vcf --covariates /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.4.SC/SC_clusters.txt --use-covariates 2 --no-distances > ${noext}_SC.txt
# CC
pyseer --min-af 0.05 --max-af 0.95 --phenotypes ${noext}_filteredCC.pheno --phenotype-column phenotype --vcf $level2/SNP.vcf --covariates /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.5.CC/CC_clusters.txt --use-covariates 2 --no-distances > ${noext}_CC.txt
# RAxML
pyseer --min-af 0.05 --max-af 0.95 --lmm --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --similarity /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.6.RAxML/EOD_LOD_VLOD_CDC_RAxML_K.tsv > ${noext}_RAxML.txt
# IQtree
pyseer --min-af 0.05 --max-af 0.95 --lmm --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --similarity /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.7.IQtree/EOD_LOD_VLOD_CDC_IQtree_K.tsv > ${noext}_IQtree.txt
# snp_kinship_matrix
pyseer --min-af 0.05 --max-af 0.95 --lmm --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --similarity /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.8.SNP_kinship_matrix/snp_kinship.tsv > ${noext}_snp_kinship.txt
# unitig_kinship_matrix
pyseer --min-af 0.05 --max-af 0.95 --lmm --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --similarity /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.9.Unitig_kinship_matrix/unitig_kinship.tsv > ${noext}_unitig_kinship.txt
# COG_kinship_matrix
pyseer --min-af 0.05 --max-af 0.95 --lmm --phenotypes $file --phenotype-column phenotype --vcf $level2/SNP.vcf --similarity /n/hanage_gbs_gwas_l3/Lab/GBS-GWAS-pipeline/Nextflow_pipeline_EOD_LOD_VLOD_CDC/15.Pyseer/15.2.Subanalysis_1/15.2.10.COG_kinship_matrix/COG_kinship.tsv > ${noext}_COG_kinship.txt
EOF

for file in "${PHENO_FILES[@]}"; do
    sbatch --export=ALL,PHENO_FILE="$file",SNP_DEPTH="$SNP_DEPTH" run_pyseer.sh
done
;;

# -----------------------------------------------------------------------------
summarise)
# summarise results

if [ "$SET" = "set1" ]; then
    printf "freq\tMUT\tratio\tsim\tcorrection\tvalue\n" > sim_GWAS_results.txt
else
    printf "freq\tHI\tMUT\tratio\tsim\tcorrection\tvalue\n" > sim_GWAS_results.txt
fi

for f in "${RESULT_FILES[@]}"; do
    line2=$(sed -n '2p' "$f" | cut -f1-6)
    if [ "$SET" = "set1" ]; then
        IFS='/' read -r lvl1 lvl2 lvl3 fname <<< "$f"
    else
        IFS='/' read -r lvl1 hi lvl2 lvl3 fname <<< "$f"
        hi=$(echo "$hi" | sed 's/^hi_//')
    fi
    freq=$(echo "$lvl1" | sed 's/freq_//; s/pct//; s/.*/0.&/')
    mut=$(echo "$lvl2" | sed 's/^[^_]*_//')
    ratio=$(echo "$lvl3" | sed 's/ratio_EOD//; s/_LOD/:/')
    sim=$(echo "$fname" | sed 's/sim_//; s/_.*//' | sed 's/^0*//')
    correction=$(echo "$fname" | sed 's/sim_[0-9]*_//; s/\.txt//')
    if [ "$SET" = "set1" ]; then
        printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$freq" "$mut" "$ratio" "$sim" "$correction" "$line2"
    else
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$freq" "$hi" "$mut" "$ratio" "$sim" "$correction" "$line2"
    fi
done >> sim_GWAS_results.txt
;;

*) echo "Usage: bash $0 <set1|set2> <vcf|filter|pyseer|summarise>"; exit 1 ;;
esac
