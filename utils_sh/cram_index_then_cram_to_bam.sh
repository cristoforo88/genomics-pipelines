#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Logging
# ============================================================
LOGDIR="logs"
mkdir -p "$LOGDIR"
TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
LOGFILE="${LOGDIR}/cram_to_sorted_bam_${TIMESTAMP}.log"

# Log stdout + stderr to file and screen
exec > >(tee -a "$LOGFILE") 2>&1

trap 'echo "[ERROR] Script failed at line $LINENO"; exit 1' ERR

START_TIME=$(date +%s)

echo "============================================================"
echo "CRAM → SORTED BAM pipeline started"
echo "Start time : $(date)"
echo "Log file   : $LOGFILE"
echo "============================================================"
echo

# ============================================================
# Config
# ============================================================
REF="/home/clonevo-cgrasso/reference/hg38_bundle/Homo_sapiens_assembly38.fasta"
CRAM_DIR="/project/clonevo/Share/cgrasso/biobank/WGS"
BAM_DIR="${CRAM_DIR}/BAM"

CPU="${CPU:-8}"

# Samtools temp directory (FAST + LOCAL)
TMPDIR="/project/clonevo/Share/cgrasso/tmp"
mkdir -p "$TMPDIR"

mkdir -p "$BAM_DIR"

# ============================================================
# Inputs
# ============================================================
CRAMS=(
  "PMGBM709AAC_PMCRZ117GGV_WGS.cram"
  "PMRBM000CAZ_PMCRZ480YAW_WGS.cram"
  "PMRBM000CBP_PMCRZ535AZX_WGS.cram"
  "PMRBM000CBU_PMCRZ572XCP_WGS.cram"
  "PMRBM000CCG_PMCRZ276DRS_WGS.cram"
)

# ============================================================
# Sanity checks
# ============================================================
command -v samtools >/dev/null 2>&1 || {
  echo "[FATAL] samtools not found in PATH"
  exit 1
}

[[ -f "$REF" ]] || {
  echo "[FATAL] Reference FASTA not found: $REF"
  exit 1
}

[[ -f "${REF}.fai" ]] || {
  echo "[FATAL] Reference FASTA index missing: ${REF}.fai"
  echo "Run: samtools faidx $REF"
  exit 1
}

echo "Reference FASTA : $REF"
echo "CRAM directory  : $CRAM_DIR"
echo "BAM directory   : $BAM_DIR"
echo "Temp directory  : $TMPDIR"
echo "Threads         : $CPU"
echo

# ============================================================
# Main loop
# ============================================================
for cram in "${CRAMS[@]}"; do
  cram_path="${CRAM_DIR}/${cram}"

  if [[ ! -f "$cram_path" ]]; then
    echo "[WARN] Missing CRAM: $cram_path — skipping"
    echo
    continue
  fi

  base="$(basename "$cram" .cram)"
  bam_sorted="${BAM_DIR}/${base}.sorted.bam"

  echo "------------------------------------------------------------"
  echo "[INFO] Processing: $cram"
  echo "------------------------------------------------------------"

  # ----------------------------------------------------------
  # 1) Index CRAM if needed
  # ----------------------------------------------------------
  if [[ ! -f "${cram_path}.crai" ]]; then
    echo "[INFO] CRAM index missing → creating ${cram}.crai"
    samtools index -@ "$CPU" "$cram_path"
  else
    echo "[OK]   CRAM index exists"
  fi

  # ----------------------------------------------------------
  # 2) Stream CRAM → sorted BAM (NO intermediate BAM)
  # ----------------------------------------------------------
  if [[ ! -f "$bam_sorted" ]]; then
    echo "[INFO] Streaming CRAM → sorted BAM"
    samtools view -@ "$CPU" -T "$REF" -b "$cram_path" \
      | samtools sort -@ "$CPU" -T "${TMPDIR}/${base}" -o "$bam_sorted" -
  else
    echo "[OK]   Sorted BAM already exists"
  fi

  # ----------------------------------------------------------
  # 3) Index sorted BAM
  # ----------------------------------------------------------
  if [[ ! -f "${bam_sorted}.bai" ]]; then
    echo "[INFO] Indexing sorted BAM"
    samtools index -@ "$CPU" "$bam_sorted"
  else
    echo "[OK]   BAM index already exists"
  fi

  echo "[DONE] $cram"
  echo
done

# ============================================================
# Finish
# ============================================================
END_TIME=$(date +%s)
RUNTIME=$((END_TIME - START_TIME))

echo "============================================================"
echo "Pipeline finished successfully"
echo "End time  : $(date)"
echo "Runtime   : ${RUNTIME}s"
echo "Log file  : $LOGFILE"
echo "============================================================"
