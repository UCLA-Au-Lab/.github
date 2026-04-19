#!/usr/bin/env bash
# Chunked per-chromosome merge — parallelized, BCF intermediates.
#
# Key changes from the original chunk_merg_all.sh:
#   1. Chunk merges run in parallel (PARALLEL_CHUNKS-way) instead of serially.
#   2. Intermediate chunk files are BCF (-Ob) instead of VCF.gz — no gzip
#      overhead between the chunk pass and the final merge pass.
#   3. Chromosomes can optionally run in parallel (PARALLEL_CHROMS > 1).
#   4. Thread budget: peak cores ≈ PARALLEL_CHROMS × PARALLEL_CHUNKS × THREADS_PER_CHUNK
#      during the chunk phase; PARALLEL_CHROMS × THREADS during the final merge.
#
# Override any knob via env, e.g.:
#   CHROMS="3 6 7" THREADS=8 PARALLEL_CHUNKS=8 PARALLEL_CHROMS=2 ./scripts/chunk_merge_all.sh

set -euo pipefail
export xml_catalog_files_libxml2="${xml_catalog_files_libxml2-}"

# ---------------------------------------------------------------------------
# Configurable knobs
# ---------------------------------------------------------------------------
if [[ -n "${CHROMS:-}" ]]; then
  read -r -a CHROMS <<< "${CHROMS}"
else
  CHROMS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22)
fi
OUT_DIR="${OUT_DIR:-output}"
THREADS="${THREADS:-4}"                   # bcftools threads for final per-chrom merge
CHUNK_SIZE="${CHUNK_SIZE:-1000}"          # input VCFs per chunk
PARALLEL_CHUNKS="${PARALLEL_CHUNKS:-4}"  # chunk-merge jobs in parallel per chromosome
PARALLEL_CHROMS="${PARALLEL_CHROMS:-1}"  # chromosomes processed in parallel
THREADS_PER_CHUNK="${THREADS_PER_CHUNK:-1}"  # bcftools threads per chunk-merge job

if [[ ! ${CONTIG_PREFIX+set} ]]; then
  CONTIG_PREFIX="chr"
fi
RUN_ID="${RUN_ID:-$(date +%Y%m%d_%H%M%S)}"

set +u
source /opt/conda/etc/profile.d/conda.sh
conda activate genomics
set -u

# Export everything that subshells (xargs -P) need.
export OUT_DIR THREADS CHUNK_SIZE PARALLEL_CHUNKS THREADS_PER_CHUNK \
       CONTIG_PREFIX RUN_ID FORCE="${FORCE:-}"
export MERGE_LOG_DIR="${OUT_DIR}/logs/merge"
export NORMALIZED_DIR="${OUT_DIR}/normalized"

# ---------------------------------------------------------------------------
# _merge_chunk <chunk_list_file>
#   Reads _MERGE_REGION and _MERGE_BASE from the environment (set by the
#   calling _process_chrom before launching xargs -P).
# ---------------------------------------------------------------------------
_merge_chunk() {
  local chunk="$1"
  local chunk_name
  chunk_name=$(basename "${chunk}" .txt)
  local chunk_bcf="${_MERGE_BASE}/chunks/${chunk_name}.bcf"
  local log="${_MERGE_BASE}/logs/${chunk_name}.log"

  echo "[chunk] ${chunk_name}"
  bcftools merge --threads "${THREADS_PER_CHUNK}" \
    -r "${_MERGE_REGION}" -Ob -o "${chunk_bcf}" -l "${chunk}" &>"${log}"
  bcftools index "${chunk_bcf}" >>"${log}" 2>&1
  echo "[done]  ${chunk_name}"
}
export -f _merge_chunk

# ---------------------------------------------------------------------------
# _process_chrom <chrom>
# ---------------------------------------------------------------------------
_process_chrom() {
  local chrom="$1"
  local region="${CONTIG_PREFIX}${chrom}"
  local final_vcf="${OUT_DIR}/merged/by_chrom/${region}.cohort.merged.vcf.gz"
  local final_tbi="${final_vcf}.tbi"

  if [[ -s "${final_vcf}" && -s "${final_tbi}" && -z "${FORCE}" ]]; then
    echo "[skip] ${region} already merged"
    return 0
  fi

  local base="${OUT_DIR}/tmp/chunk_merge_${region}/${RUN_ID}"
  mkdir -p "${base}/lists" "${base}/logs" "${base}/chunks" \
           "${OUT_DIR}/merged/by_chrom" "${MERGE_LOG_DIR}"

  local list_file="${OUT_DIR}/tmp/merge_inputs_${region}.txt"
  if [[ ! -s "${list_file}" ]]; then
    find "${NORMALIZED_DIR}" -maxdepth 1 -name '*.normalized.vcf.gz' | sort \
      > "${list_file}"
  fi

  split -d -l "${CHUNK_SIZE}" --additional-suffix=.txt \
    "${list_file}" "${base}/lists/${region}_chunk_"

  local chunk_lists="${base}/lists/chunk_lists.txt"
  ls "${base}/lists/${region}_chunk_"*.txt | sort > "${chunk_lists}"

  local run_log="${base}/run.log"
  : > "${run_log}"
  local n_chunks
  n_chunks=$(wc -l < "${chunk_lists}")
  echo "[info] ${region}: ${n_chunks} chunks, ${PARALLEL_CHUNKS}-way parallel, BCF intermediates (run_id=${RUN_ID})" \
    | tee -a "${run_log}"

  # Pass region and base to _merge_chunk via the environment so xargs -P
  # subshells inherit them without needing extra quoting gymnastics.
  export _MERGE_REGION="${region}" _MERGE_BASE="${base}"
  xargs -a "${chunk_lists}" -n 1 -P "${PARALLEL_CHUNKS}" \
    bash -c '_merge_chunk "$1"' _

  # Derive BCF output paths from the same sorted chunk list (avoids glob).
  local chunk_outputs="${base}/chunk_outputs.txt"
  while IFS= read -r chunk; do
    echo "${base}/chunks/$(basename "${chunk}" .txt).bcf"
  done < "${chunk_lists}" > "${chunk_outputs}"

  local final_log="${MERGE_LOG_DIR}/${region}.chunked.final.log"
  echo "[final] merging ${region}" | tee -a "${run_log}"
  bcftools merge --threads "${THREADS}" -r "${region}" -Oz -o "${final_vcf}" \
    -l "${chunk_outputs}" &>"${final_log}"
  tabix -f -p vcf "${final_vcf}" >>"${final_log}" 2>&1
  echo "[final] completed ${region}" | tee -a "${run_log}"

  rm -rf "${base}/chunks"
}
export -f _process_chrom

# ---------------------------------------------------------------------------
# Main: process all chromosomes, optionally in parallel.
# ---------------------------------------------------------------------------
if (( PARALLEL_CHROMS > 1 )); then
  printf '%s\n' "${CHROMS[@]}" \
    | xargs -n 1 -P "${PARALLEL_CHROMS}" bash -c '_process_chrom "$1"' _
else
  for chrom in "${CHROMS[@]}"; do
    _process_chrom "${chrom}"
  done
fi
