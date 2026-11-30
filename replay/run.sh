#!/bin/sh
# Run the three scripts and each guarded negative control separately.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=${PYTHON:-python}
"$python" -I -B -c 'import platform, sys, numpy, mpmath; print(platform.platform()); print(sys.version); print("numpy="+numpy.__version__+" mpmath="+mpmath.__version__); sys.exit((platform.python_version(), numpy.__version__, mpmath.__version__) != ("3.12.11", "2.2.6", "1.4.1"))'
printf 'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1\n'
sha256sum run.sh requirements.txt DynJ14/replay.py DynJ15/replay.py DynJ16/replay.py
log=$(mktemp)
trap 'rm -f "$log"' EXIT

run_case() {
    script=$1 expected=$2 diagnostic=$3
    shift 3
    printf '\n%s %s\n' "$script" "$*"
    code=0
    "$python" -I -B "$script" "$@" > "$log" 2>&1 || code=$?
    cat "$log"
    printf 'exit=%s; expected=%s\n' "$code" "$expected"
    test "$code" -eq "$expected" && grep -Fxq "$diagnostic" "$log"
}

mutants() {
    script=$1 prefix=$2
    while IFS='|' read -r flag diagnostic; do
        run_case "$script" 1 "$prefix$diagnostic" --mutant "$flag" || return 1
    done
}

run_case DynJ14/replay.py 0 'PASS: finite N0 comparator only'
mutants DynJ14/replay.py 'FAIL: ' <<'CASES'
scaling|fast frequency scaling
odd|normal odd reflection
green|exact full-band scalar Green identity
floor|positive true-width floor
normal-identity|normal diagonal plus off-diagonal identity
telescoping|finite difference telescoping
tail|cubic normalized odd tail
weighted-residual|finite weighted residual scale
positive-margin|finite diagonal positive margin
diagonal-reflection|pairing even reflection
signed-rayleigh|signed top spectral value
coulomb-cap|radial bare integral cap
crossing|finite symmetric crossing endpoints
holder|Holder potential integrability exponents
CASES

run_case DynJ15/replay.py 0 'PASS: finite signed even-diagonal Rayleigh excess sentinel'
mutants DynJ15/replay.py 'FAIL: ' <<'CASES'
kappa|fixed signed strengths and co-scaled J10a kappa, eta
dominance|finite J10a signed transfer and difference sentinels
scale|finite first-transfer asymptotic coefficient sentinel
tail|finite Delta_m/F_1 cubic-tail sentinels
telescoping|finite signed normal-row telescoping identity
rayleigh|finite signed even-diagonal Rayleigh excess sentinel
CASES

run_case DynJ16/replay.py 0 'PASS: finite n=0 signed even-diagonal Rayleigh sentinel'
mutants DynJ16/replay.py 'FAIL: ' <<'CASES'
net|explicit positive net-strength hypothesis
monotonicity|finite direct signed-transfer positivity and monotonicity
envelope|finite positive-envelope majorization sentinels
floor|finite actual signed diagonal-floor sentinels
scale|finite first-transfer j^2 asymptotic-coefficient sentinel
tail|finite signed Delta_m/epsilon cubic-tail sentinels
telescope|finite signed normal-row telescoping identity
rayleigh|finite n=0 signed even-diagonal Rayleigh sentinel
CASES

printf '\nPASS: 3 separate baselines and 28 intended mutant failures\n'
