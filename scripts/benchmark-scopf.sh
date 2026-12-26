#!/usr/bin/env bash
# Surveys the SCOPF's evaluator over every GO Challenge 1 scenario of the fetched bundles
#   (docs/ScopfChecklist.md, phases S2 to S4, each judged by the bar written there before it
#   ran): scores each scenario's c_slack solution and its baselines, the AC OPF's base case
#   carried over, on every contingency: with the AC OPF's defaults, (S3) with Challenge 1's
#   soft limits, and (S4) the default baseline's base case with each contingency's response by
#   a power flow. Each scenario runs in its own process (ybus_powerflow's scopf_evaluate example)
#   under a time limit and an address-space limit, so a scenario that fails is recorded as such
#   instead of stopping the survey.
#
# Usage: scripts/benchmark-scopf.sh [<output.csv>]
#   First runs the evaluator's and the OPF's data tests (and with the responses, theirs) with
#   YBUS_REQUIRE_CASES=1, and stops if any fails. Then writes a CSV line per solution and
#   scenario, c_slack's, the baseline's, the soft baseline's and the response's, in path
#   order, to <output.csv> (default target/scopf-survey.csv) and to stdout as it goes, with
#   each process's status and peak memory. Each solution's detail file, the base case's and
#   each contingency's penalty and largest violations, and the response's sources.csv, go
#   below target/scopf-survey-details/. Needs
#   GNU time (/usr/bin/time) and the data (scripts/fetch-go-c1.sh, or GO_C1_DIR naming an
#   existing copy).
#
#   YBUS_BENCH_TIMEOUT    the time limit per scenario, in seconds (default 3600)
#   YBUS_BENCH_MEMORY     the address-space limit per scenario, in GiB (default 10)
#   YBUS_BENCH_SCENARIOS  a pattern the scenario paths below the data folder must match, as
#                         grep -E reads it (default: every scenario), for a trial run
#   YBUS_BENCH_SKIP_TESTS set to 1 to skip the tests, for a trial run only: the survey's record
#                         needs them
#   YBUS_BENCH_SOFT       set to 0 to leave out the soft baseline, as S2's survey had it
#   YBUS_BENCH_RESPOND    set to 1 to add the responses (S4), built with the rayon feature to
#                         answer each scenario's contingencies in parallel
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$("${ROOT}/scripts/fetch-go-c1.sh")"
OUT="${1:-${ROOT}/target/scopf-survey.csv}"
# Absolute, since the loop runs from the data folder
mkdir -p "$(dirname "${OUT}")"
OUT="$(cd "$(dirname "${OUT}")" && pwd)/$(basename "${OUT}")"
DETAILS="${ROOT}/target/scopf-survey-details"
TIMEOUT="${YBUS_BENCH_TIMEOUT:-3600}"
MEMORY_GIB="${YBUS_BENCH_MEMORY:-10}"

if [[ ! -x /usr/bin/time ]]; then
    echo "error: the survey needs GNU time at /usr/bin/time (for example: apt install time)" >&2
    exit 1
fi

RESPOND=()
RESPONSE_TESTS=()
FEATURES=()
if [[ "${YBUS_BENCH_RESPOND:-0}" == 1 ]]; then
    RESPOND=(--respond)
    RESPONSE_TESTS=(--test scopf_response_test)
    FEATURES=(--features rayon)
fi

# The port still scores c_slack as evaluation.py did, and the OPF's data checks hold
if [[ "${YBUS_BENCH_SKIP_TESTS:-}" == 1 ]]; then
    echo "warning: skipping the data tests (YBUS_BENCH_SKIP_TESTS=1); not for the survey's record" >&2
else
    echo "Running the evaluator's and the OPF's data tests (YBUS_REQUIRE_CASES=1)" >&2
    GO_C1_DIR="${DATA}" YBUS_REQUIRE_CASES=1 cargo test --release --quiet \
        --manifest-path "${ROOT}/Cargo.toml" -p ybus_powerflow \
        --test go_evaluation_data_test --test go_opf_data_test "${RESPONSE_TESTS[@]}" >&2
    echo "The data tests pass" >&2
fi
SOFT=(--soft)
if [[ "${YBUS_BENCH_SOFT:-1}" == 0 ]]; then
    SOFT=()
fi

cargo build --release --quiet --manifest-path "${ROOT}/Cargo.toml" -p ybus_powerflow \
    --example scopf_evaluate "${FEATURES[@]}"
EVALUATE="${ROOT}/target/release/examples/scopf_evaluate"

# Every scenario folder holding a case.raw, by its path below the data folder
mapfile -t SCENARIOS < <(cd "${DATA}" && find . -type d -name 'scenario_*' \
    -exec test -f '{}/case.raw' ';' -print | sed 's|^\./||' | sort -V |
    grep -E "${YBUS_BENCH_SCENARIOS:-.}" || true)
if [[ ${#SCENARIOS[@]} -eq 0 ]]; then
    echo "error: no scenario in ${DATA} matches '${YBUS_BENCH_SCENARIOS:-.}'" >&2
    exit 1
fi

HEADER="$("${EVALUATE}" --header)"
# A failed scenario's line: its path in the first column, then an empty field for every other
EMPTY="${HEADER//[^,]/}"
LOG="$(mktemp -d)"
trap 'rm -rf "${LOG}"' EXIT
echo "${HEADER},status,peak_mib" | tee "${OUT}"
# From the data folder, so the scenario column is the path below it
cd "${DATA}"
for scenario in "${SCENARIOS[@]}"; do
    # exec replaces the shell, so the limits and GNU time's measurement apply to the evaluation
    if lines="$(/usr/bin/time -f %M -o "${LOG}/rss" timeout "${TIMEOUT}" \
        bash -c 'ulimit -v "$1" && exec "${@:2}"' _ "$((MEMORY_GIB * 1024 * 1024))" \
        "${EVALUATE}" "${scenario}" "${DETAILS}/${scenario}" --no-files "${SOFT[@]}" \
        "${RESPOND[@]}" \
        2> "${LOG}/err")"; then
        status=ok
    else
        code=$?
        lines="${scenario}${EMPTY}"
        if [[ ${code} -eq 124 ]]; then
            status="over the ${TIMEOUT} s limit"
        elif grep -q "memory allocation of" "${LOG}/err"; then
            status="over the ${MEMORY_GIB} GiB limit"
        else
            status="error: $(head -n 1 "${LOG}/err" | tr ',' ';')"
        fi
    fi
    # GNU time writes the peak resident set in KiB, after any note about the exit status
    peak="$(($(tail -n 1 "${LOG}/rss") / 1024))"
    while IFS= read -r line; do
        echo "${line},${status},${peak}" | tee -a "${OUT}"
    done <<< "${lines}"
done
