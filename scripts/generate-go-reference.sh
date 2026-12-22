#!/usr/bin/env bash
# Converts scenario 1 of every GO Challenge 1 network with MATPOWER's psse2mpc, into
#   testdata/go-c1-reference/, for the cross-check in ybus_powerflow/tests/go_matpower_test.rs
#   (docs/GoParserChecklist.md, G4). The output is derived from the GO data, so it isn't
#   committed; CI caches it. See scripts/generate_go_reference.m.
#
# Usage: scripts/generate-go-reference.sh
#   Needs Octave on PATH. Uses scripts/fetch-matpower.sh for MATPOWER and scripts/fetch-go-c1.sh
#   for the GO data (so MATPOWER_DIR and GO_C1_DIR are honoured). Prints the output directory.
#   Safe to rerun: output that is complete and was made from the same MATPOWER and GO
#   directories is reused.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MATPOWER="$("${ROOT}/scripts/fetch-matpower.sh")"
MATPOWER="$(cd "${MATPOWER}" && pwd -P)"
GO="$("${ROOT}/scripts/fetch-go-c1.sh")"
GO="$(cd "${GO}" && pwd -P)"
OUT="${ROOT}/testdata/go-c1-reference"
MARKER=".ybus-go-reference"

# Complete output from the same MATPOWER and GO directories: nothing to do
if [[ -f "${OUT}/${MARKER}" ]] \
    && [[ "$(sed -n 1p "${OUT}/SOURCE")" == "source ${MATPOWER}" ]] \
    && [[ "$(sed -n 2p "${OUT}/SOURCE")" == "go ${GO}" ]]; then
    echo "${OUT}"
    exit 0
fi

if ! command -v octave > /dev/null; then
    echo "error: converting the GO data with psse2mpc needs Octave" \
        "(for example: apt install octave)" >&2
    exit 1
fi

# Build in a scratch directory and move it into place only when complete, so an interrupted
#   run never leaves output that looks finished
PART="${OUT}.part"
rm -rf "${PART}"
mkdir -p "${PART}"
octave --no-gui --quiet "${ROOT}/scripts/generate_go_reference.m" \
    "${MATPOWER}" "${GO}" "${PART}" >&2
touch "${PART}/${MARKER}"
rm -rf "${OUT}"
mv "${PART}" "${OUT}"
echo "${OUT}"
