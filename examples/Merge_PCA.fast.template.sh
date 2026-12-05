#!/bin/bash
#SBATCH -J MergeSmartPCA
#SBATCH -p compute
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --no-requeue
#SBATCH -o MergeSmartPCA.%j.out
#SBATCH -e MergeSmartPCA.%j.err

# ===== Configuration =====
# Accepts 2 or more prefixes, file paths, or comma-triples (<geno>,<snp>,<ind>)
PREFIXES=(
    "/path/to/reference_panel"
    "/path/to/ancient_samples"
)
IND1=""                      # optional override .ind for first dataset; empty uses ${PREFIXES[0]}.ind
OUTPUT_NAME="Merged_PCA"
OUTPUT_FORMAT="PACKEDANCESTRYMAP"
CHRNUM="30"
NUMOUTEVEC="10"
STRANDCHECK="NO"
PROJECT_POPS=("Ancient_Pop1" "Ancient_Pop2")
FAST_MERGEIT="fast-mergeit"
SMARTPCA="smartpca"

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
