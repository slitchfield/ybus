#!/usr/bin/env bash
# Surveys the GO Challenge 1 reader over every scenario of the fetched bundles
#   (docs/GoParserChecklist.md, phase G5, judged by the bar written there before it ran): reads
#   each scenario into a GoInstance, and solves its base case's DC and AC optimal power flows and
#   one contingency, diagnosing each AC failure. Each scenario runs in its own process
#   (ybus_powerflow's go_survey example) under a time limit and an address-space limit, so a
#   scenario that fails is recorded as such instead of stopping the survey.
#
# Usage: scripts/benchmark-go.sh [<output.csv>]
#   First runs the GO base case and file data tests with YBUS_REQUIRE_CASES=1 (the bar's item
#   3), and stops if they fail. Then writes one CSV line per scenario, in path order, to
#   <output.csv> (default target/go-survey.csv) and to stdout as it goes, with each process's
#   status and peak memory. Needs GNU time (/usr/bin/time) and the data
#   (scripts/fetch-go-c1.sh, or GO_C1_DIR naming an existing copy).
#
#   YBUS_BENCH_TIMEOUT    the time limit per scenario, in seconds (default 3600)
#   YBUS_BENCH_MEMORY     the address-space limit per scenario, in GiB (default 10)
#   YBUS_BENCH_SCENARIOS  a pattern the scenario paths below the data folder must match, as
#                         grep -E reads it (default: every scenario), for a trial run
#   YBUS_BENCH_SKIP_TESTS set to 1 to skip the tests, for a trial run only: the survey's
#                         record needs them
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$("${ROOT}/scripts/fetch-go-c1.sh")"
OUT="${1:-${ROOT}/target/go-survey.csv}"
TIMEOUT="${YBUS_BENCH_TIMEOUT:-3600}"
MEMORY_GIB="${YBUS_BENCH_MEMORY:-10}"

if [[ ! -x /usr/bin/time ]]; then
    echo "error: the survey needs GNU time at /usr/bin/time (for example: apt install time)" >&2
    exit 1
fi

# The bar's item 3: G4's revised base case bar, and the readers over the whole data
if [[ "${YBUS_BENCH_SKIP_TESTS:-}" == 1 ]]; then
    echo "warning: skipping the GO tests (YBUS_BENCH_SKIP_TESTS=1); not for the survey's record" >&2
else
    echo "Running the GO base case and file data tests (YBUS_REQUIRE_CASES=1)" >&2
    GO_C1_DIR="${DATA}" YBUS_REQUIRE_CASES=1 cargo test --release --quiet \
        --manifest-path "${ROOT}/Cargo.toml" -p ybus_powerflow \
        --test go_base_case_test --test go_files_data_test >&2
    echo "The GO tests pass" >&2
fi

cargo build --release --quiet --manifest-path "${ROOT}/Cargo.toml" -p ybus_powerflow \
    --example go_survey
SURVEY="${ROOT}/target/release/examples/go_survey"

# Every scenario folder holding a case.raw, by its path below the data folder
mapfile -t SCENARIOS < <(cd "${DATA}" && find . -type d -name 'scenario_*' \
    -exec test -f '{}/case.raw' ';' -print | sed 's|^\./||' | sort -V |
    grep -E "${YBUS_BENCH_SCENARIOS:-.}" || true)
if [[ ${#SCENARIOS[@]} -eq 0 ]]; then
    echo "error: no scenario in ${DATA} matches '${YBUS_BENCH_SCENARIOS:-.}'" >&2
    exit 1
fi

HEADER="$("${SURVEY}" --header)"
# A failed scenario's line: its path in the first column, then an empty field for every other
EMPTY="${HEADER//[^,]/}"
LOG="$(mktemp -d)"
trap 'rm -rf "${LOG}"' EXIT
mkdir -p "$(dirname "${OUT}")"
echo "${HEADER},status,peak_mib" | tee "${OUT}"
for scenario in "${SCENARIOS[@]}"; do
    # exec replaces the shell, so the limits and GNU time's measurement apply to the survey
    if line="$(/usr/bin/time -f %M -o "${LOG}/rss" timeout "${TIMEOUT}" \
        bash -c 'ulimit -v "$1" && exec "${@:2}"' _ "$((MEMORY_GIB * 1024 * 1024))" \
        "${SURVEY}" "${DATA}/${scenario}" "${DATA}" 2> "${LOG}/err")"; then
        status=ok
    else
        code=$?
        line="${scenario}${EMPTY}"
        if [[ ${code} -eq 124 ]]; then
            status="over the ${TIMEOUT} s limit"
        elif grep -q "memory allocation of" "${LOG}/err"; then
            status="over the ${MEMORY_GIB} GiB limit"
        else
            status="error: $(head -n 1 "${LOG}/err" | tr ',' ';')"
        fi
    fi
    # GNU time writes the peak resident set in KiB, after any note about the exit status
    echo "${line},${status},$(($(tail -n 1 "${LOG}/rss") / 1024))" | tee -a "${OUT}"
done
