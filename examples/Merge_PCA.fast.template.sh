#!/bin/bash
#SBATCH -J MergeSmartPCA
#SBATCH -p cn-long
#SBATCH -A cna
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --exclude=io01
#SBATCH --no-requeue
#SBATCH -o MergeSmartPCA.%j.out
#SBATCH -e MergeSmartPCA.%j.err

# ===== Configuration =====
# Accepts 2 or more prefixes, file paths, or comma-triples (<geno>,<snp>,<ind>)
PREFIXES=(
    "/data1/user/sunld/4.Donkey/2.SNP/1.Panel/3.Bi_TV_MAF_LD/domestic_207_TV_MAF01_geno01_LD"
    "/data1/user/sunld/4.Donkey/2.SNP/3.PCA/11.Mod207_Auto_Bi_TV_MAF_geno_LD_My18_Pub31_AllPseudo/1.CallPseudo/Result_All45_TV/All45_TV"
)
IND1=""                      # optional override .ind for first dataset; empty uses ${PREFIXES[0]}.ind
OUTPUT_NAME="Merged_PCA"
OUTPUT_FORMAT="PACKEDANCESTRYMAP"
CHRNUM="30"
NUMOUTEVEC="10"
STRANDCHECK="NO"
PROJECT_POPS=("CN_Dalete" "CN_Mazongshan" "CN_Kuiyu" "CN_PanJZ" "IR_ShahrIQumis" "IR_Chalow" "IR_DoshanTepe" "TR_Acemhoyuk" "TR_Yenikapi" "FR_Boinville" "FR_Marseille" "IT_Tarquinia" "IT_Fiumarella" "IL_Nizzana" "PT_Albufeira")
FAST_MERGEIT="/data1/user/sunld/bin/fast-mergeit/fast-mergeit"
SMARTPCA="/data1/apps/EIG/EIG-7.2.1/bin/smartpca"

set -euo pipefail
export LC_ALL=C

[[ ${#PREFIXES[@]} -ge 2 && -n "$OUTPUT_NAME" && ${#PROJECT_POPS[@]} -gt 0 ]] || {
    echo "ERROR: provide >=2 PREFIXES, OUTPUT_NAME, and PROJECT_POPS." >&2
    exit 1
}

RUN_DIR="$SLURM_SUBMIT_DIR/Result_PCA_${SLURM_JOB_ID}"
mkdir "$RUN_DIR"
export TMPDIR="$RUN_DIR"

SUMMARY="$RUN_DIR/summary.tsv"
printf 'step\tsamples\tsnps\tref_pops\tproj_pops\tsec\n' > "$SUMMARY"

OUT_PREFIX="$RUN_DIR/$OUTPUT_NAME"
MERGE_CMD=(
    "$FAST_MERGEIT"
    --in "${PREFIXES[@]}"
    --out "$OUT_PREFIX"
    --format "$OUTPUT_FORMAT"
    --numchrom "$CHRNUM"
    --strandcheck "$STRANDCHECK"
)
if [[ -n "$IND1" ]]; then
    MERGE_CMD+=(--ind1 "$IND1")
fi

t0=$SECONDS
/usr/bin/time -v "${MERGE_CMD[@]}" > "$RUN_DIR/merge.log"
dt=$((SECONDS - t0))
nsamp=$(wc -l < "${OUT_PREFIX}.ind")
nsnp=$(wc -l < "${OUT_PREFIX}.snp")
printf 'fast-mergeit\t%s\t%s\t-\t-\t%s\n' "$nsamp" "$nsnp" "$dt" >> "$SUMMARY"

PROJECT_LIST="$RUN_DIR/project.poplist"
REFERENCE_LIST="$RUN_DIR/reference.poplist"
PCA_PAR="$RUN_DIR/smartpca.par"
THREADS="$SLURM_CPUS_PER_TASK"

printf '%s\n' "${PROJECT_POPS[@]}" > "$PROJECT_LIST"
awk '
    NR == FNR { project[$1] = 1; next }
    NF >= 3 && $3 != "Ignore" {
        if ($3 in project) { found[$3] = 1; next }
        if (!reference[$3]++) { print $3; nref++ }
    }
    END {
        for (pop in project) if (!(pop in found)) {
            print "ERROR: project population absent from merged .ind: " pop > "/dev/stderr"
            failed = 1
        }
        if (!nref) { print "ERROR: no reference population left for PCA." > "/dev/stderr"; failed = 1 }
        exit failed
    }
' "$PROJECT_LIST" "${OUT_PREFIX}.ind" > "$REFERENCE_LIST"

cat > "$PCA_PAR" <<EOF
genotypename: ${OUT_PREFIX}.geno
snpname: ${OUT_PREFIX}.snp
indivname: ${OUT_PREFIX}.ind
evecoutname: ${OUT_PREFIX}.projected.evec
evaloutname: ${OUT_PREFIX}.projected.eval
poplistname: ${REFERENCE_LIST}
numchrom: ${CHRNUM}
numoutevec: ${NUMOUTEVEC}
numoutlieriter: 0
lsqproject: YES
numthreads: ${THREADS}
EOF

export OMP_NUM_THREADS="$THREADS" OPENBLAS_NUM_THREADS="$THREADS" MKL_NUM_THREADS="$THREADS"
t0=$SECONDS
/usr/bin/time -v "$SMARTPCA" -p "$PCA_PAR" > "$RUN_DIR/smartpca.log"
dt=$((SECONDS - t0))

printf 'smartpca\t%s\t%s\t%s\t%s\t%s\n' \
    "$nsamp" \
    "$nsnp" \
    "$(wc -l < "$REFERENCE_LIST")" \
    "$(wc -l < "$PROJECT_LIST")" \
    "$dt" >> "$SUMMARY"

printf 'OK\t%s\n' "$SUMMARY"
