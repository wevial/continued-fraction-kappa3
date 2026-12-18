#!/usr/bin/env python3
"""
kappa2_rigorous.py

A ball-arithmetic enclosure (Arb, python-flint 0.9.0) of kappa2, the CLT variance
of sum ln a_k under the Gauss measure.

    kappa2 = kappa2_iid + 2 nu(L1 v1),   kappa2_iid = E ln^2 a - m^2,  m = E ln a = ln K0,
    (I - L0) v1 = g := (L1 - m) h0,   nu(v1) = 0,
    nu = integral over [0,1] (the left eigenvector of L0 at eigenvalue 1),
    h0 = 1/((1+x) ln 2),  L_t f(x) = sum n^t (n+x)^-2 f(1/(n+x)),  L1 = d/dt L_t at 0.
(Rayleigh-Schroedinger at second order; kappa2 = lambda''(0) - lambda'(0)^2.)

Enclosure. v~ is a polynomial (degree < n, Chebyshev zeros collocation on [0,2]),
v~0 = v~ - nu(v~) h0, rho = (I - L0) v~ - g = (I - L0) v~0 - g, which lies in V0 = ker nu. Then
  v~0 - v1 = (I - L0)^-1 rho,  ||(I - L0)^-1 on V0||_X <= Bres  (gap_certificate.py),
  |nu(L1 (v~0 - v1))| <= S1 Bres ||rho||_X,   X = H^inf(E_1.58), foci (0,2),
  nu(L1 v~0) = nu(L1 v~) - nu(v~) m.
||rho||_X <= sum_k |c_k(P_N' rho)| w_k  +  Lemma2.9(N') * sup_{E_R} |rho|, with the crude
  sup_{E_R}|rho| <= sup_R|v~| + S sup_r|v~| + S1 sup_r|h0| + |m| sup_R|h0|  (Lemma 3.2 for L0, L1).
S1 >= sup_{z in E_R} sum ln n |n+z|^-2 (nearest point of E_R to -n is the vertex).

Exact pieces:
  L0 v~(x) = sum_q p_q zeta(2+q, 1+x), where v~(u) = sum_q p_q u^q;
  nu(L1 v~) = sum_q p_q/(q+1) G(q+1), with G(s) = sum_n ln n (n^-s - (n+1)^-s)
            = sum_{n>=2} n^-s ln(n/(n-1))   (summation by parts);
  L1 h0(x) = (1/ln2) sum_n ln n / ((n+x)(n+x+1));
  E ln^r a = (1/ln2) sum_n ln^r n * (-ln(1 - (n+1)^-2)).
Tails use Hurwitz zeta and its s-derivatives (acb_series.zeta), with the remainder
bounds stated at each use and added as ball radii.

Run: python3 -I kappa2_rigorous.py 80 300              (13 s, radius 8e-28)
     PREC=1100 python3 -I kappa2_rigorous.py 120 400  (49 s, radius 1.2e-42)
(n = 120 at the default 600 bits loses the enclosure to ball growth in the monomial conversion.)
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # sibling modules under python3 -I
from flint import arb, acb, arb_mat, acb_series, ctx, fmpz
import gap_certificate as gc
from rigour_setup import S_bound, lemma29

ctx.prec = int(__import__("os").environ.get("PREC", 600))
MD = 100                     # direct-sum cutoff for n-sums


def zeta_derivs(s, a, order):
    """[zeta(s,a), zeta'(s,a), zeta''(s,a), ...] (derivatives in s), rigorous:
    acb_series.zeta returns Taylor coefficients zeta^(k)/k!."""
    co = acb_series.zeta(acb_series([acb(s), 1], prec=order + 1), acb(a)).coeffs()
    return [co[k].real * _fact(k) for k in range(order + 1)]


def _fact(k):
    f = 1
    for i in range(2, k + 1):
        f *= i
    return f


def pm(x):
    """ball [-x, x]"""
    return arb(0, arb(x).upper())


# ---------- E ln^r a, r = 1, 2 ----------
def log_moments(K=60, J=80):
    ln2 = arb(2).log()
    E = [arb(0), arb(0)]
    for n in range(2, MD + 1):
        p = -(1 - arb(1) / (n + 1) ** 2).log()
        ln = arb(n).log()
        E[0] += ln * p
        E[1] += ln * ln * p
    # tail n > MD, m = n+1 >= M1 = MD+2: ln(m-1) = ln m + lam(m), lam = -sum_j m^-j / j
    M1 = MD + 2
    d = [arb(0)] * (J + 1)              # lam^2 = sum_j d_j m^-j
    for j in range(2, J + 1):
        d[j] = sum((arb(1) / (a * (j - a)) for a in range(1, j)), arb(0))
    Z = {}
    def z(s, k):
        if (s, k) not in Z:
            Z[s, k] = zeta_derivs(s, M1, 2)
        return Z[s, k][k]
    for k in range(1, K + 1):
        s = 2 * k
        t1 = -z(s, 1) - sum((z(s + j, 0) / j for j in range(1, J + 1)), arb(0))
        t2 = z(s, 2) + 2 * sum((z(s + j, 1) / j for j in range(1, J + 1)), arb(0)) \
            + sum((d[j] * z(s + j, 0) for j in range(2, J + 1)), arb(0))
        # j-truncation: dropped terms total <= ~2.05 zeta(s+J-1, M1) (ln m <= m^2, d_j <= 2); 10x that is used
        err = 10 * z(s + J - 1, 0)
        E[0] += (t1 + pm(err)) / k
        E[1] += (t2 + pm(err)) / k
    # k-truncation: sum_{k>K} (1/k) sum_{n>MD} ln^r n (n+1)^-2k <= sum_{k>K} sum_n n^(1-2k) <= MD^(2-2K)
    kerr = arb(MD) ** (2 - 2 * K)
    E = [(e + pm(kerr)) / ln2 for e in E]
    return E[0], E[1]


# ---------- G(s) = sum_{n>=2} n^-s ln(n/(n-1)) ----------
def G_table(smax, N2=10, J=200):
    """G(s) for s = 1..smax. Head n <= N2 direct; tail sum_j (1/j) zeta(s+j, N2+1),
    remainder <= sum_{j>J} zeta(s+j, N2+1)/j <= 2 zeta(s+J+1, N2+1)."""
    out = {}
    for s in range(1, smax + 1):
        g = sum((arb(n) ** (-s) * (arb(n) / (n - 1)).log() for n in range(2, N2 + 1)), arb(0))
        g += sum((acb(s + j).zeta(acb(N2 + 1)).real / j for j in range(1, J + 1)), arb(0))
        g += pm(2 * acb(s + J + 1).zeta(acb(N2 + 1)).real)
        out[s] = g
    return out


# ---------- L1 h0 at real x in [0,2] ----------
class L1h0:
    def __init__(self, I=120):
        self.I = I
        self.ln2 = arb(2).log()
        # -zeta'(2+i, MD+1) = sum_{n>MD} ln n n^-(2+i)
        self.Zp = [-zeta_derivs(2 + i, MD + 1, 1)[1] for i in range(I + 2)]

    def __call__(self, x):
        tot = sum((arb(n).log() / ((n + x) * (n + x + 1)) for n in range(2, MD + 1)), arb(0))
        # tail: 1/((n+x)(n+x+1)) = n^-2 sum_i e_i n^-i, e_i = sum_{a+b=i} (-x)^a (-(x+1))^b
        e = []
        for i in range(self.I + 1):
            e.append(sum(((-x) ** a * (-(x + 1)) ** (i - a) for a in range(i + 1)), arb(0)))
        tot += sum((e[i] * self.Zp[i] for i in range(self.I + 1)), arb(0))
        # remainder: |e_i| <= (i+1) 3^i, sum_{n>MD} ln n n^-(2+i) <= Zp[0] MD^-i
        I = self.I
        rem = sum(((i + 1) * arb(3) ** i * self.Zp[0] * arb(MD) ** (-i) for i in range(I + 1, I + 40)), arb(0)) * 2
        tot += pm(rem)
        return tot / self.ln2


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 80
    Np = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    t0 = time.time()
    R, r = arb("2.15"), arb("1.58")
    m, E2 = log_moments()
    k2iid = E2 - m * m
    print(f"m = E ln a  = {m.str(40)}")
    print(f"kappa2_iid  = {k2iid.str(40)}")
    print(f"  [{time.time() - t0:.0f} s]")
    # resolvent bound on V0 in X = H^inf(E_1.58)
    cert = gc.main(60, quiet=True)
    import builtins
    gc.print = builtins.print
    Bres = cert[2]
    S = arb(S_bound(R, arb(0))[0].upper())
    xlR = 1 - (R + 1 / R) / 2
    xlr = 1 - (r + 1 / r) / 2
    # S1 >= sum ln n (n + xlR)^-2: head to M, tail <= (M/(M+xl))^2 (ln M + 1)/M
    M = 20000
    S1 = sum((arb(k).log() / (k + xlR) ** 2 for k in range(2, M + 1)), arb(0)) \
        + (arb(M) / (M + xlR)) ** 2 * (arb(M).log() + 1) / M
    S1 = arb(S1.upper())
    print(f"Bres = {Bres.str(6)}, S = {S.str(8)}, S1 = {S1.str(8)}  [{time.time() - t0:.0f} s]")
    # ---- v~ by collocation at n Chebyshev zeros on [0,2] ----
    A, nu, hc = gc.build(n)
    pi = arb.pi()
    ln2 = arb(2).log()
    l1h0 = L1h0()
    ys = [((2 * i + 1) * pi / (2 * n)).cos() for i in range(n)]
    xs = [1 + y for y in ys]
    Ty = [gc.cheb_vals(n, y) for y in ys]
    gv = [l1h0(x) - m / ((1 + x) * ln2) for x in xs]
    gcf = [2 * sum((gv[i] * Ty[i][k] for i in range(n)), arb(0)) / n for k in range(n)]
    gcf[0] /= 2
    Mb = arb_mat(n, n)
    for k in range(n):
        for l in range(n):
            Mb[k, l] = (1 if k == l else 0) - A[k, l] + hc[k] * nu[l]
    c = Mb.solve(arb_mat(n, 1, gcf))
    c = [arb(c[k, 0].mid()) for k in range(n)]           # v~: an exact polynomial from here on
    print(f"v~ solved, degree {n - 1}  [{time.time() - t0:.0f} s]")
    # monomial coefficients in u: v~(u) = sum_q p_q u^q
    Bm = gc.cheb_monomial(n)
    p = [sum((c[l] * arb(Bm[l][q]) for l in range(q, n) if Bm[l][q] != 0), arb(0)) for q in range(n)]
    nu_v = sum((p[q] / (q + 1) for q in range(n)), arb(0))
    G = G_table(n)
    nuL1v = sum((p[q] / (q + 1) * G[q + 1] for q in range(n)), arb(0))
    print(f"nu(v~) = {nu_v.str(10)},  nu(L1 v~) = {nuL1v.str(40)}  [{time.time() - t0:.0f} s]")
    # ---- residual rho at N' Chebyshev zeros ----
    ysp = [((2 * i + 1) * pi / (2 * Np)).cos() for i in range(Np)]
    rho = []
    for y in ysp:
        x = 1 + y
        v = sum((c[l] * t for l, t in enumerate(gc.cheb_vals(n, y))), arb(0))
        a = acb(1 + x)
        L0v = sum((p[q] * acb(2 + q).zeta(a).real for q in range(n)), arb(0))
        rho.append(v - L0v - l1h0(x) + m / ((1 + x) * ln2))
    print(f"residual evaluated at {Np} points  [{time.time() - t0:.0f} s]")
    wr = lambda k: (r ** k + r ** (-k)) / 2
    wR = lambda k: (R ** k + R ** (-k)) / 2
    interp = arb(0)
    for k in range(Np):
        ck = 2 * sum((rho[i] * gc_cheb(ysp[i], k) for i in range(Np)), arb(0)) / Np
        if k == 0:
            ck /= 2
        interp += abs(ck) * wr(k)
    supr_v = sum((abs(c[l]) * wr(l) for l in range(n)), arb(0))
    supR_v = sum((abs(c[l]) * wR(l) for l in range(n)), arb(0))
    supr_h = 1 / (ln2 * (1 + xlr))
    supR_h = 1 / (ln2 * (1 + xlR))
    crude = supR_v + S * supr_v + S1 * supr_h + abs(m) * supR_h
    tailI = lemma29(R, r, Np) * crude
    rho_norm = arb((interp + tailI).upper())
    print(f"||rho||_X <= {rho_norm.str(5)}   (interpolant part {interp.str(3)}, Lemma 2.9 part {tailI.str(3)}, crude sup {crude.str(4)})")
    err = S1 * Bres * rho_norm
    nuL1v1 = nuL1v - nu_v * m + pm(err)
    kappa2 = k2iid + 2 * nuL1v1
    print(f"|nu(L1(v~0 - v1))| <= {arb(err.upper()).str(4)}")
    print(f"ENCLOSURE: kappa2 in {kappa2.str(60, radius=True)}")
    print(f"  radius {arb(kappa2.rad()).str(4)}")
    # checks against the independent value (crosscheck/cumulants_mp.out, N = 70, all 60 printed digits, about 45 converged; not rigorous) and a control
    ref = arb("1.22973014271279189596546947759199405554974054307116293440851")
    print(f"  contains cumulants_mp.out value: {kappa2.contains(ref)}")
    off = 10 * arb(kappa2.rad())
    print(f"  control: contains that value + 10 radii (must be False): {kappa2.contains(ref + off)}")
    print(f"time {time.time() - t0:.0f} s")


_TCACHE = {}
def gc_cheb(y, k):
    key = id(y)
    if key not in _TCACHE:
        _TCACHE[key] = (y, gc.cheb_vals(_NP_MAX, y))
    return _TCACHE[key][1][k]


_NP_MAX = int(sys.argv[2]) if len(sys.argv) > 2 else 300

if __name__ == "__main__":
    main()
