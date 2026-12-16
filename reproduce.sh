#!/usr/bin/env bash
# reproduce.sh: recompute the ball-arithmetic enclosure of kappa3 and check it. See README.md.
#
#   ./reproduce.sh                 install python-flint 0.9.0 (pinned by hash) into a virtual environment (network),
#                                  run the four scripts, compare their output with results/, run the controls
#   CROSSCHECK=1 ./reproduce.sh    also rerun the non-rigorous collocation in crosscheck/ (about 7 more minutes)
#
# Needs: bash, python3 >= 3.10 with venv and pip, on Linux (x86-64 or arm64) or macOS. Python is run with -I.
# Work files go to $CFK_WORK (default ./work). About 5 minutes on 2 CPUs.
set -euo pipefail
cd "$(dirname "$0")"
ROOT=$PWD
WORK=${CFK_WORK:-$ROOT/work}
PYTHON=${PYTHON:-python3}

T0=$(date +%s)
step() { printf '\n== [+%ds] %s\n' "$(( $(date +%s) - T0 ))" "$*"; }
die() { echo "FAILED: $*" >&2; exit 1; }

# ---------------------------------------------------------------- environment (network)
step "python-flint 0.9.0 into $WORK/venv (pip --require-hashes --only-binary=:all:)"
"$PYTHON" -I -c 'import sys; sys.exit(sys.version_info < (3, 10))' || die "need python3 >= 3.10"
mkdir -p "$WORK/out"
[ -x "$WORK/venv/bin/python" ] || "$PYTHON" -I -m venv "$WORK/venv"
PY="$WORK/venv/bin/python"
"$PY" -I -m pip install --quiet --disable-pip-version-check --no-cache-dir --no-input \
  --require-hashes --only-binary=:all: -r requirements.txt
"$PY" -I -c 'import sys, flint; print("python", sys.version.split()[0], "| python-flint", flint.__version__); sys.exit(flint.__version__ != "0.9.0")' \
  || die "python-flint is not 0.9.0"

# ---------------------------------------------------------------- the computation (offline from here)
run() { (cd scripts && "$PY" -I -B "$@"); }
O=$WORK/out

step "rigour_setup.py: hypotheses (A) and (B) of the cited lemmas, and the r = 1.54 control"
run rigour_setup.py | tee "$O/rigour_setup.out"

step "gap_certificate.py: spectral-gap certificate at n = 40 and n = 60, and the CONTROL=wrongnu control"
{ run gap_certificate.py; echo; run gap_certificate.py 60; echo; echo "== control"; CONTROL=wrongnu run gap_certificate.py; } \
  | tee "$O/gap_certificate.out" | grep -E '^(n = |CERTIFIED|  hence|not certified)'

step "kappa2_rigorous.py: 80 300, then PREC=1100 120 400"
{ run kappa2_rigorous.py 80 300; echo; echo "== PREC=1100"; PREC=1100 run kappa2_rigorous.py 120 400; } \
  | tee "$O/kappa2_rigorous.out" | grep -E '^(ENCLOSURE|  contains|  control|time)'

step "kappa3_rigorous.py: 80 300, then PREC=1100 120 400, then the CONTROL=noC2h1 control"
{ run kappa3_rigorous.py 80 300
  echo "== PREC=1100, 120 400"; PREC=1100 run kappa3_rigorous.py 120 400
  echo "== CONTROL=noC2h1, 80 300 (must exclude the reference value)"
  CONTROL=noC2h1 run kappa3_rigorous.py 80 300 | grep -E '^(ENCLOSURE|  kappa[23] contains|  control:)'
} | tee "$O/kappa3_rigorous.out" | grep -E '^(==|ENCLOSURE|  kappa[23] contains|  control|time)'

# ---------------------------------------------------------------- checks
step "compare with results/: every line identical except running times"
"$PY" -I - "$O" results <<'PY' || die "output differs from results/"
import re, sys, difflib
new, old = sys.argv[1], sys.argv[2]
def norm(path):
    out = []
    for line in open(path):
        line = re.sub(r'\[\d+ s\]', '[_ s]', line)
        line = re.sub(r'^time \d+ s$', 'time _ s', line)
        line = re.sub(r'matrix built in \d+ s', 'matrix built in _ s', line)
        out.append(line)
    return out
bad = 0
for name in ('rigour_setup.out', 'gap_certificate.out', 'kappa2_rigorous.out', 'kappa3_rigorous.out'):
    a, b = norm(f'{old}/{name}'), norm(f'{new}/{name}')
    if a != b:
        bad += 1
        sys.stdout.writelines(difflib.unified_diff(a, b, f'results/{name}', f'new/{name}'))
    else:
        print(f'{name}: {len(a)} lines identical (running times excepted)')
sys.exit(bad)
PY

step "check the claim and the certified bounds, and that each control fails for its reason"
"$PY" -I - "$O" <<'PY' || die "a check failed"
import re, sys
O = sys.argv[1]
rs, gap = open(f'{O}/rigour_setup.out').read(), open(f'{O}/gap_certificate.out').read()
k2, k3 = open(f'{O}/kappa2_rigorous.out').read(), open(f'{O}/kappa3_rigorous.out').read()
ok = True
def check(cond, msg):
    global ok
    print(('ok    ' if cond else 'FAIL  ') + msg)
    ok = ok and bool(cond)

# the claim
p = k3.split('== PREC=1100, 120 400\n')[1].split('== CONTROL')[0]
check('ENCLOSURE: kappa3 in [2.07547307036466179912818833822823081072 +/- 5.51e-39]\n' in p,
      'kappa3 in [2.07547307036466179912818833822823081072 +/- 5.51e-39] (PREC=1100, n = 120, N\' = 400)')
check('ENCLOSURE: kappa2 in [1.22973014271279189596546947759199405554974 +/- 1.70e-42]\n' in k2,
      'kappa2 in [1.22973014271279189596546947759199405554974 +/- 1.70e-42] (PREC=1100)')
# the certified bounds the enclosure uses
check(re.search(r'^\(A\) R=2\.15, r=1\.58: VERIFIED: ', rs, re.M), '(A) every branch maps E_2.15 into E_1.58')
check('(B) R=2.15, |Re t| <= 0: leftmost point [-0.307558 +/- 1.40e-7], S_R <= [2.88344 +/- 4.34e-6]' in rs, '(B) S_R <= 2.8835')
g60 = gap.split('\n\nn = 60')[1].split('== control')[0]
check('CERTIFIED: ||L0^7 on V0||_(H^inf(E_1.58)) <= [0.3173 +/- 2.48e-5] < 1' in g60, '||L0^7 on V0|| <= 0.3174 (n = 60)')
check('<= [76.10 +/- 4.02e-3]' in g60, '||(I - L0)^-1 on V0|| <= 76.11 (n = 60)')
check(k3.count('Bres = [76.0960 +/- 1.22e-5]') == 2, 'both kappa3 runs use that resolvent bound')
# control 1: r = 1.54 is below the sampled optimum 1.5525; the inclusion check must fail, at the branch n = 1
m = re.search(r'^\(A\) control R=2\.15, r=1\.54 .*: fails as it should: fails at n=1, arc \d+: ', rs, re.M)
check(m and 'VERIFIED' not in m.group(0), 'control r = 1.54: (A) fails, at branch n = 1')
# control 2: with int_0^2 in place of int_0^1 the projection keeps the eigenvalue-1 direction: no decay, no certificate
c = gap.split('== control\n')[1]
mq = [float(x) for x in re.findall(r'\|\|A\^\(j-1\)Q\|\|_w <= \[([0-9.e-]+)', c)]
check('CONTROL=wrongnu' in c and 'nu(h) = [1.5849625007211561815' in c, 'control wrongnu: nu(h0) is int_0^2 h0 = log2(3), not 1')
check('not certified for j <= 12' in c and 'CERTIFIED' not in c, 'control wrongnu: nothing certified for j <= 12')
check(len(mq) == 12 and min(mq[2:]) > 0.7, f'control wrongnu: ||A^(j-1) Q||_w stays above 0.7 for j >= 3 (min {min(mq[2:]):.4f})')
# control 3 (structural): drop nu(C2 h1) from lambda3; the enclosure must then exclude the collocation value
c3 = k3.split('== CONTROL=noC2h1')[1]
check('kappa3 contains cumulants_mp.out value: False' in c3 and 'kappa2 contains cumulants_mp.out value: True' in c3,
      'control noC2h1: kappa3 excludes the collocation value, kappa2 still contains it')
sys.exit(0 if ok else 1)
PY

# ---------------------------------------------------------------- optional cross-check (not part of the proof)
if [ "${CROSSCHECK:-0}" = 1 ]; then
  step "CROSSCHECK: non-rigorous collocation, N = 60 and 70 (mpmath 1.3.0, pinned by hash; about 7 minutes)"
  [ -x "$WORK/venv-mp/bin/python" ] || "$PYTHON" -I -m venv "$WORK/venv-mp"
  "$WORK/venv-mp/bin/python" -I -m pip install --quiet --disable-pip-version-check --no-cache-dir --no-input \
    --require-hashes --only-binary=:all: -r crosscheck/requirements.txt
  (cd crosscheck && "$WORK/venv-mp/bin/python" -I -B cumulants_mp.py 60 70) | tee "$O/cumulants_mp.out"
  "$PY" -I - "$O/cumulants_mp.out" crosscheck/cumulants_mp.out <<'PY' || die "cross-check differs from crosscheck/cumulants_mp.out"
import re, sys
def rows(path):
    d, N = {}, None
    for line in open(path):
        m = re.match(r'N=(\d+) ', line)
        if m: N = int(m.group(1)); continue
        m = re.match(r'  (lambda0 - 1|kappa1 - ln K0|kappa\d) +=', line)
        if m and N in (60, 70): d[N, m.group(1)] = line.split('=', 1)[1].strip()
    return d
a, b = rows(sys.argv[1]), rows(sys.argv[2])
print(f'{len(a)} values for N = 60, 70', 'identical to crosscheck/cumulants_mp.out' if a == b and len(a) == 12 else 'DIFFER')
sys.exit(not (a == b and len(a) == 12))
PY
fi

step "ALL CHECKS PASSED"
