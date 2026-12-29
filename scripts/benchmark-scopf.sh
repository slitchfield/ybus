#!/usr/bin/env bash
# Surveys the SCOPF's evaluator over every GO Challenge 1 scenario of the fetched bundles
#   (docs/ScopfChecklist.md, phases S2 to S5, each judged by the bar written there before it
#   ran): scores each scenario's c_slack solution and its baselines, the AC OPF's base case
#   carried over, on every contingency: with the AC OPF's defaults, (S3) with Challenge 1's
#   soft limits, and (S4) the default baseline's base case with each contingency's response by
#   a power flow. Or (S5, YBUS_BENCH_DC=1) runs each scenario's DC SCOPF by contingency
#   screening instead, or (S6, YBUS_BENCH_AC=1) its AC SCOPF. Each scenario runs in its own process (ybus_powerflow's scopf_evaluate
#   example, dc_scopf or ac_scopf) under a time limit and an address-space limit, so a scenario that
#   fails is recorded as such instead of stopping the survey.
#
# Usage: scripts/benchmark-scopf.sh [<output.csv>]
#   First runs the evaluator's and the OPF's data tests (and with the responses, theirs) with
#   YBUS_REQUIRE_CASES=1, and stops if any fails. Then writes a CSV line per solution and
#   scenario, c_slack's, the baseline's, the soft baseline's and the response's, in path
#   order, to <output.csv> (default target/scopf-survey.csv) and to stdout as it goes, with
#   each process's status and peak memory. Each solution's detail file, the base case's and
#   each contingency's penalty and largest violations, and the response's sources.csv, go
#   below target/scopf-survey-details/, and so does each scenario's result.csv, its lines,
#   written once it ends: a resumed survey skips the scenarios that have one, and the output
#   is rewritten in path order at the end. While it runs, the output holds the lines in the
#   order the scenarios end. Needs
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
#   YBUS_BENCH_DC         set to 1 for the DC SCOPF (S5) in place of the evaluation: one CSV
#                         line per scenario (default target/scopf-dc-survey.csv), each round's
#                         record in target/scopf-dc-survey-details/<scenario>/rounds.csv, built
#                         with the rayon feature to check the contingencies in parallel; the
#                         data tests are the DC OPF's, the check's and the loop's
#   YBUS_BENCH_AC         set to 1 for the AC SCOPF (S6) likewise: target/scopf-ac-survey.csv,
#                         and rounds.csv below target/scopf-ac-survey-details/; the data tests
#                         are the evaluator's, the responses' and the loop's
#   YBUS_BENCH_AC_ARGS    settings for it, as ac_scopf's name=value arguments, separated by
#                         spaces (default: none, so its defaults)
#   YBUS_BENCH_DETAILS    the details' folder, in place of the default
#   YBUS_BENCH_RESUME     set to 1 to resume an interrupted survey: the scenarios with a
#                         result.csv are kept, not run again, and the rest run as usual.
#                         Otherwise every scenario's old result.csv is removed first
#   YBUS_BENCH_JOBS       how many scenarios run at once (default 1). With more than one, each
#                         gets RAYON_NUM_THREADS of the cores divided among them, unless it's
#                         set; the times are then the shared machine's
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$("${ROOT}/scripts/fetch-go-c1.sh")"
DC="${YBUS_BENCH_DC:-0}"
AC="${YBUS_BENCH_AC:-0}"
if [[ "${DC}" == 1 && "${AC}" == 1 ]]; then
    echo "error: YBUS_BENCH_DC and YBUS_BENCH_AC are two surveys: set one" >&2
    exit 1
fi
if [[ "${DC}" == 1 ]]; then
    OUT="${1:-${ROOT}/target/scopf-dc-survey.csv}"
elif [[ "${AC}" == 1 ]]; then
    OUT="${1:-${ROOT}/target/scopf-ac-survey.csv}"
else
    OUT="${1:-${ROOT}/target/scopf-survey.csv}"
fi
# Absolute, since the loop runs from the data folder
mkdir -p "$(dirname "${OUT}")"
OUT="$(cd "$(dirname "${OUT}")" && pwd)/$(basename "${OUT}")"
DETAILS="${ROOT}/target/scopf-survey-details"
if [[ "${DC}" == 1 ]]; then
    DETAILS="${ROOT}/target/scopf-dc-survey-details"
elif [[ "${AC}" == 1 ]]; then
    DETAILS="${ROOT}/target/scopf-ac-survey-details"
fi
if [[ -n "${YBUS_BENCH_DETAILS:-}" ]]; then
    mkdir -p "${YBUS_BENCH_DETAILS}"
    DETAILS="$(cd "${YBUS_BENCH_DETAILS}" && pwd)"
fi
TIMEOUT="${YBUS_BENCH_TIMEOUT:-3600}"
MEMORY_GIB="${YBUS_BENCH_MEMORY:-10}"

if [[ ! -x /usr/bin/time ]]; then
    echo "error: the survey needs GNU time at /usr/bin/time (for example: apt install time)" >&2
    exit 1
fi

RESPOND=()
TESTS=(--test go_evaluation_data_test --test go_opf_data_test)
FEATURES=()
EXAMPLE=scopf_evaluate
if [[ "${YBUS_BENCH_RESPOND:-0}" == 1 ]]; then
    RESPOND=(--respond)
    TESTS+=(--test scopf_response_test)
    FEATURES=(--features rayon)
fi
if [[ "${DC}" == 1 ]]; then
    TESTS=(--test go_opf_data_test --test scopf_dc_check_test --test scopf_dc_screening_test)
    FEATURES=(--features rayon)
    EXAMPLE=dc_scopf
elif [[ "${AC}" == 1 ]]; then
    TESTS=(--test go_evaluation_data_test --test scopf_response_test --test scopf_ac_test)
    FEATURES=(--features rayon)
    EXAMPLE=ac_scopf
fi

# The port still scores c_slack as evaluation.py did, and the OPF's data checks hold
if [[ "${YBUS_BENCH_SKIP_TESTS:-}" == 1 ]]; then
    echo "warning: skipping the data tests (YBUS_BENCH_SKIP_TESTS=1); not for the survey's record" >&2
else
    echo "Running the data tests (YBUS_REQUIRE_CASES=1): ${TESTS[*]}" >&2
    GO_C1_DIR="${DATA}" YBUS_REQUIRE_CASES=1 cargo test --release --quiet \
        --manifest-path "${ROOT}/Cargo.toml" -p ybus_powerflow "${FEATURES[@]}" \
        "${TESTS[@]}" >&2
    echo "The data tests pass" >&2
fi
SOFT=(--soft)
if [[ "${YBUS_BENCH_SOFT:-1}" == 0 ]]; then
    SOFT=()
fi

cargo build --release --quiet --manifest-path "${ROOT}/Cargo.toml" -p ybus_powerflow \
    --example "${EXAMPLE}" "${FEATURES[@]}"
EVALUATE="${ROOT}/target/release/examples/${EXAMPLE}"
if [[ "${DC}" == 1 ]]; then
    ARGS=()
elif [[ "${AC}" == 1 ]]; then
    read -r -a ARGS <<< "${YBUS_BENCH_AC_ARGS:-}"
else
    ARGS=(--no-files "${SOFT[@]}" "${RESPOND[@]}")
fi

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
JOBS="${YBUS_BENCH_JOBS:-1}"
if ! [[ "${JOBS}" =~ ^[1-9][0-9]*$ ]]; then
    echo "error: YBUS_BENCH_JOBS must be a positive count, not '${JOBS}'" >&2
    exit 1
fi
if (( JOBS > 1 )) && [[ -z "${RAYON_NUM_THREADS:-}" ]]; then
    export RAYON_NUM_THREADS="$(( $(nproc) / JOBS > 0 ? $(nproc) / JOBS : 1 ))"
fi
LOG="$(mktemp -d)"
trap 'rm -rf "${LOG}"' EXIT
# An interrupt stops the scenarios running, and none of them records a result: the flag first,
#   so a scenario its stop ends sees it, then each scenario's processes, parents first, so no
#   parent goes on to record its child's failure
INTERRUPTED="${LOG}/interrupted"
descendants() {
    local child
    for child in $(pgrep -P "$1" || true); do
        echo "${child}"
        descendants "${child}"
    done
}
interrupt() {
    trap - INT TERM
    touch "${INTERRUPTED}"
    local job pids=()
    for job in $(jobs -p); do
        # shellcheck disable=SC2207 # PIDs, one a line
        pids+=("${job}" $(descendants "${job}"))
    done
    if [[ ${#pids[@]} -gt 0 ]]; then
        kill -TERM "${pids[@]}" 2> /dev/null || true
    fi
    wait 2> /dev/null || true
    echo "interrupted: YBUS_BENCH_RESUME=1 resumes the survey from its scenarios' results" >&2
    exit 130
}
trap interrupt INT TERM

# Each scenario's lines, once it ends
result() {
    echo "${DETAILS}/$1/result.csv"
}
if [[ "${YBUS_BENCH_RESUME:-0}" != 1 ]]; then
    for scenario in "${SCENARIOS[@]}"; do
        rm -f "$(result "${scenario}")"
    done
fi
# The header, and the lines of the scenarios a resumed survey keeps, in path order
collect() {
    echo "${HEADER},status,peak_mib"
    for scenario in "${SCENARIOS[@]}"; do
        if [[ -f "$(result "${scenario}")" ]]; then
            cat "$(result "${scenario}")"
        fi
    done
}
collect | tee "${OUT}"

# Runs scenario $1, with $2 its own log folder's name
run_scenario() {
    local scenario="$1" log="${LOG}/$2" lines status code peak line out
    mkdir -p "${log}" "${DETAILS}/${scenario}"
    # exec replaces the shell, so the limits and GNU time's measurement apply to the evaluation
    if lines="$(/usr/bin/time -f %M -o "${log}/rss" timeout "${TIMEOUT}" \
        bash -c 'ulimit -v "$1" && exec "${@:2}"' _ "$((MEMORY_GIB * 1024 * 1024))" \
        "${EVALUATE}" "${scenario}" "${DETAILS}/${scenario}" "${ARGS[@]}" \
        2> "${log}/err")"; then
        status=ok
    else
        code=$?
        lines="${scenario}${EMPTY}"
        if [[ ${code} -eq 124 ]]; then
            status="over the ${TIMEOUT} s limit"
        elif grep -q "memory allocation of" "${log}/err"; then
            status="over the ${MEMORY_GIB} GiB limit"
        else
            status="error: $(head -n 1 "${log}/err" | tr ',' ';')"
        fi
    fi
    if [[ -e "${INTERRUPTED}" ]]; then
        return 0
    fi
    # GNU time writes the peak resident set in KiB, after any note about the exit status
    peak="$(($(tail -n 1 "${log}/rss") / 1024))"
    out="$(result "${scenario}")"
    while IFS= read -r line; do
        echo "${line},${status},${peak}"
    done <<< "${lines}" > "${out}.partial"
    # Renamed once whole, so an interrupted scenario leaves no result.csv
    mv "${out}.partial" "${out}"
    # One write each, so the lines of scenarios ending together don't interleave
    tee -a "${OUT}" < "${out}"
}

# From the data folder, so the scenario column is the path below it
cd "${DATA}"
running=0
started=0
for scenario in "${SCENARIOS[@]}"; do
    if [[ -f "$(result "${scenario}")" ]]; then
        continue
    fi
    if (( running >= JOBS )); then
        wait -n
        running=$((running - 1))
    fi
    run_scenario "${scenario}" "${started}" &
    running=$((running + 1))
    started=$((started + 1))
done
wait
# In path order
collect > "${OUT}.sorted"
mv "${OUT}.sorted" "${OUT}"
