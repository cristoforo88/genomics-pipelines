 #!/usr/bin/env bash
set -euo pipefail

# -------------------------
# Logging
# -------------------------
LOGDIR="logs"
mkdir -p "$LOGDIR"
TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
LOGFILE="${LOGDIR}/cram_to_bam_${TIMESTAMP}.log"
exec > >(tee -a "$LOGFILE") 2>&1

trap 'echo "[ERROR] Failed at line $LINENO"; exit 1' ERR

# -------------------------
# Config
# -------------------------
REF="/home/clonevo-cgrasso/reference/hg38_bundle/Homo_sapiens_assembly38.fasta"
CRAM_DIR="/project/clonevo/Share/cgrasso/biobank/WGS"

# output folders
BAM_DIR="${CRAM_DIR}/BAM"
mkdir -p "$BAM_DIR"

# threads for samtools
CPU="${CPU:-8}"

# -------------------------
# Inputs (edit this list)
# -------------------------
CRAMS=(
  "PMGBM709AAC_PMCRZ717GGV_WGS.cram"
  "PMGBM856AAC_PMCRZ422WRD_WGS.cram"
  "PMGBM871AAC_PMCRZ777DAP_WGS.cram"
  "PMGBM985AAD_PMCRZ657JAX_WGS.cram"
  "PMLBM000DIA_PMCRZ441FOQ_WGS.cram"
  "PMLBM000KWI_PMCRZ277WBL_WGS.cram"
  "PMRBM000CAZ_PMCRZ480YAW_WGS.cram"
  "PMRBM000CBP_PMCRZ535AZX_WGS.cram"
  "PMRBM000CBU_PMCRZ572XCP_WGS.cram"
  "PMRBM000CCG_PMCRZ276DRS_WGS.cram"
)

echo "============================================================"
echo "CRAM→BAM pipeline started: $(date)"
echo "Log file: ${LOGFILE}"
echo "Reference: ${REF}"
echo "CRAM_DIR: ${CRAM_DIR}"
echo "BAM_DIR:  ${BAM_DIR}"
echo "CPU:      ${CPU}"
echo "============================================================"
echo

# -------------------------
# Sanity checks
# -------------------------
command -v samtools >/dev/null 2>&1 || { echo "[FATAL] samtools not found in PATH"; exit 1; }
[[ -f "$REF" ]] || { echo "[FATAL] Reference not found: $REF"; exit 1; }
[[ -f "${REF}.fai" ]] || { echo "[FATAL] Reference FASTA index missing: ${REF}.fai (run: samtools faidx $REF)"; exit 1; }

# -------------------------
# Process
# -------------------------
for cram in "${CRAMS[@]}"; do
  cram_path="${CRAM_DIR}/${cram}"

  if [[ ! -f "$cram_path" ]]; then
    echo "[WARN] Missing CRAM: $cram_path (skipping)"
    echo
    continue
  fi

  echo "------------------------------------------------------------"
  echo "[INFO] Processing: $cram"
  echo "------------------------------------------------------------"

  # 1) Index CRAM if missing
  if [[ ! -f "${cram_path}.crai" ]]; then
    echo "[INFO] CRAM index missing -> creating: ${cram}.crai"
    samtools index -@ "$CPU" "$cram_path"
  else
    echo "[OK]   CRAM index exists: ${cram}.crai"
  fi

  # output names
  base="$(basename "$cram_path" .cram)"
  bam_unsorted="${BAM_DIR}/${base}.bam"
  bam_sorted="${BAM_DIR}/${base}.sorted.bam"

  # 2) Convert CRAM -> BAM (unsorted) unless already there
  if [[ ! -f "$bam_unsorted" ]]; then
    echo "[INFO] Converting CRAM -> BAM: ${bam_unsorted}"
    samtools view -@ "$CPU" -T "$REF" -b "$cram_path" -o "$bam_unsorted"
  else
    echo "[OK]   BAM exists (unsorted): $(basename "$bam_unsorted")"
  fi

  # 3) Sort BAM
  if [[ ! -f "$bam_sorted" ]]; then
    echo "[INFO] Sorting BAM -> ${bam_sorted}"
    samtools sort -@ "$CPU" -o "$bam_sorted" "$bam_unsorted"
  else
    echo "[OK]   Sorted BAM exists: $(basename "$bam_sorted")"
  fi

  # 4) Index sorted BAM
  if [[ ! -f "${bam_sorted}.bai" ]]; then
    echo "[INFO] Indexing sorted BAM -> ${bam_sorted}.bai"
    samtools index -@ "$CPU" "$bam_sorted"
  else
    echo "[OK]   BAM index exists: $(basename "${bam_sorted}.bai")"
  fi

  # optional: remove unsorted BAM to save space
  # echo "[INFO] Removing unsorted BAM to save space: $bam_unsorted"
  # rm -f "$bam_unsorted"

  echo "[DONE] $cram"
  echo
done

echo "============================================================"
echo "All done: $(date)"
echo "Log file: ${LOGFILE}"
echo "============================================================"

