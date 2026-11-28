#!/usr/bin/env bash
# Does a fresh run reproduce the published reference run?
#
#   scripts/check_against_reference.sh RUN_DIR
#
# Hashes RUN_DIR the way scripts/check_reproducibility.sh does and compares the
# hashes with docs/results/reference/hashes.tsv, the reference run behind every
# number in the docs. VCF records, BAM alignments and hap.py summaries must match.
# File bytes and the BAM header are reported, not required: BGZF compression
# (libdeflate) picks its code by CPU, so the bytes are the open question on a
# CPU the reference run did not use. The CPU model and its AVX-512 support go
# into the report, so a byte difference can be traced to the machine.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IMAGE="${TOOLS_IMAGE:-hg002-mini/tools:1.0.0}"
REF="${ROOT}/docs/results/reference/hashes.tsv"
[[ $# -eq 1 ]] || { echo "usage: $0 RUN_DIR" >&2; exit 2; }
# docker -v needs an absolute path; a missing directory stops here, before docker
RUN="$(cd "$1" && pwd)"

in_tools() {  # run a command in the tools image with the run mounted at /r
  docker run --rm -u "$(id -u):$(id -g)" -v "${RUN}:/r:ro" "${IMAGE}" bash -c "$1"
}
sha() { sha256sum "$1" | cut -c1-16; }
expected() { awk -F '\t' -v k="$1" '$1 == k { print $2 }' "${REF}"; }

cpu="$(sed -n 's/^model name[[:space:]]*:[[:space:]]*//p' /proc/cpuinfo | head -1)"
if grep -qw avx512bw /proc/cpuinfo; then avx512="есть"; else avx512="нет"; fi

verdict=0
report="${ROOT}/results/reference_check.md"
mkdir -p "${ROOT}/results"
{
  echo "# Сверка с эталонным прогоном"
  echo
  echo "Прогон: \`$(basename "${RUN}")\`. Процессор: ${cpu:-неизвестен}, AVX-512: ${avx512}."
  echo
  echo "| уровень | эталон | прогон | совпадает | обязателен |"
  echo "|---|---|---|---|---|"
} > "${report}"

row() {  # row LEVEL KEY HASH REQUIRED
  local want same="да"
  want="$(expected "$2")"
  # An empty hash means a command failed; "" must never pass as equal (D-09).
  if [[ -z "$3" || -z "${want}" ]]; then
    echo "ERROR: empty checksum for '$1' (command failed or key '$2' missing in ${REF})" >&2
    exit 3
  fi
  if [[ "$3" != "${want}" ]]; then
    same="нет"
    [[ "$4" == "required" ]] && verdict=1
  fi
  echo "| $1 | \`${want}\` | \`$3\` | ${same} | $([[ "$4" == required ]] && echo да || echo нет) |" >> "${report}"
  printf '%-24s %s  %s  %s\n' "$1" "${want}" "$3" "${same}"
}

# Hashes go into variables first: under `set -e` a failing command substitution
# in an assignment stops the script, inside an argument list it does not.
h=$(in_tools 'set -o pipefail; bcftools view -H /r/HG002.vcf.gz | sha256sum | cut -c1-16')
row "VCF, записи" vcf_records "${h}" required
h=$(in_tools 'set -o pipefail; samtools view /r/HG002.bam | sha256sum | cut -c1-16')
row "BAM, выравнивания" bam_records "${h}" required
for t in giab_v5.0q giab_v4.2.1; do
  h=$(sha "${RUN}/${t}.summary.csv")
  row "hap.py ${t}" "happy_${t}" "${h}" required
done
h=$(sha "${RUN}/HG002.vcf.gz")
row "VCF, байты" vcf_bytes "${h}" informational
h=$(in_tools 'set -o pipefail; samtools view --no-PG -H /r/HG002.bam | sha256sum | cut -c1-16')
row "BAM, заголовок" bam_header "${h}" informational
h=$(sha "${RUN}/HG002.bam")
row "BAM, байты" bam_bytes "${h}" informational

{
  echo
  if (( verdict == 0 )); then
    echo "**Итог: записи VCF, выравнивания и итоги hap.py совпали с эталонным прогоном.**"
  else
    echo "**Итог: результат отличается от эталонного прогона.** См. docs/REPRODUCIBILITY.md."
  fi
} >> "${report}"
echo "report: ${report}" >&2
exit "${verdict}"
