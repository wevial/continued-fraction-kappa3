#!/usr/bin/env python3
"""
kappa3_rigorous.py

A ball-arithmetic enclosure (Arb, python-flint 0.9.0) of kappa3, the third asymptotic
cumulant of sum ln a_k under the Gauss measure. Same method as kappa2_rigorous.py,
carried one order further.

Rayleigh-Schroedinger. L_t = sum_r t^r C_r, C_r = L_r / r!,
L_r f(x) = sum_n ln^r n (n+x)^-2 f(1/(n+x)). With nu = int_0^1 (left eigenvector of
L0, exact), h0 = 1/((1+x) ln 2), eigenvector normalised by nu(h(t)) = 1:
    lambda1 = nu(C1 h0) = m = E ln a
    (I - L0) h1 = (C1 - m) h0,                          nu(h1) = 0
    lambda2 = nu(C1 h1) + nu(C2 h0)
    (I - L0) h2 = (C1 - m) h1 + (C2 - lambda2) h0,      nu(h2) = 0
    lambda3 = nu(C1 h2) + nu(C2 h1) + nu(C3 h0)
    kappa2 = 2 lambda2 - m^2,   kappa3 = 6 (lambda3 - m lambda2 + m^3/3)
    nu(C_r h0) = E ln^r a / r!        (nu L_r h0 = integral of ln^r a1 over the Gauss measure)

Enclosure. X = H^inf(E_1.58), foci (0,2); ||(I - L0)^-1 on V0||_X <= Bres (gap_certificate.py).
Step 1 (as kappa2_rigorous.py): v~ polynomial, v~0 = v~ - nu(v~) h0, rho1 = (I - L0) v~ - g1,
    ||h1 - v~0||_X <= eps1 := Bres ||rho1||_X.
Step 2: lam2~ := nu(C1 v~0) + E2/2, so |lambda2 - lam2~| <= S1 eps1   (|nu(C1 f)| <= S1 ||f||_X).
    g2~ := (C1 - m) v~0 + (C2 - lam2~) h0 has nu(g2~) = 0 exactly (nu(v~0) = 0).
    w~ polynomial, w~0 = w~ - nu(w~) h0, rho2 = (I - L0) w~ - g2~  (in V0).
    (I - L0)(h2 - w~0) = (C1 - m)(h1 - v~0) - (lambda2 - lam2~) h0 - rho2, all in V0, so
    ||h2 - w~0||_X <= eps2 := Bres (||rho2||_X + (S1 + |m|) eps1 + S1 eps1 ||h0||_X).
    ||C1||_{X->X} <= S1: the branches map E_R into E_r, so E_r into E_r, and
    sum ln n |n+z|^-2 <= S1 on E_R (nearest point of E_R to -n is the vertex).
Step 3: nu(C1 h2) = nu(C1 w~0) +- S1 eps2,   nu(C2 h1) = nu(C2 v~0) +- (S2/2) eps1,
    S2 >= sup_{E_R} sum ln^2 n |n+z|^-2.
||rho||_X for each residual: Chebyshev interpolant at N' zeros (exact weighted l1 norm)
plus Lemma 2.9(N') * crude sup_{E_R}|rho|, the crude sup from Lemma 3.2 for L0, L1, L2.

Exact pieces (all tails rigorous, remainders stated at each use and added as radii):
  L0 p(x) = sum_q p_q zeta(2+q, 1+x) for p(u) = sum_q p_q u^q;
  L1 p(x): head n <= MD direct, tail sum_q p_q sum_i C(-s,i) x^i Z1[s+i], s = 2+q,
           Z_r[s] = sum_{n>MD} ln^r n n^-s = (-1)^r zeta^(r)(s, MD+1);
  nu(L_r p) = sum_q p_q G_r(q+1)/(q+1), G_r(s) = sum_{n>=2} n^-s (ln^r n - ln^r (n-1));
  L_r h0(x) = (1/ln2) sum_n ln^r n / ((n+x)(n+x+1));
  E ln^r a = (1/ln2) sum_n ln^r n * (-ln(1 - (n+1)^-2)).

Run: python3 -I kappa3_rigorous.py 80 300
     PREC=1100 python3 -I kappa3_rigorous.py 120 400
     CONTROL=noC2h1 ... : drops nu(C2 h1) from lambda3; the enclosure must then exclude the
     crosscheck/cumulants_mp.out value.
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # sibling modules under python3 -I
from math import comb
from flint import arb, acb, arb_mat, acb_series, ctx
import gap_certificate as gc
from rigour_setup import S_bound, lemma29

ctx.prec = int(os.environ.get("PREC", 600))
MD = 100
CONTROL = os.environ.get("CONTROL")


def zeta_derivs(s, a, order):
    """[zeta(s,a), zeta'(s,a), ...] (derivatives in s); acb_series gives zeta^(k)/k!."""
    co = acb_series.zeta(acb_series([acb(s), 1], prec=order + 1), acb(a)).coeffs()
    f, out = 1, []
    for k in range(order + 1):
        if k:
            f *= k
        out.append(co[k].real * f)
    return out


def pm(x):
    return arb(0, arb(x).upper())


# ---------- E ln^r a, r = 1, 2, 3 ----------
def log_moments(K=60, J=80, rmax=3):
    ln2 = arb(2).log()
    E = [arb(0)] * (rmax + 1)
    for n in range(2, MD + 1):
        p = -(1 - arb(1) / (n + 1) ** 2).log()
        ln = arb(n).log()
        for r in range(1, rmax + 1):
            E[r] += ln ** r * p
    # tail n > MD, m = n+1 >= M1: ln(m-1) = ln m + lam(m), lam = -sum_j m^-j/j,
    # ln^r(m-1) = sum_p C(r,p) ln^(r-p) m lam^p, lam^p = sum_j D[p][j] m^-j.
    M1 = MD + 2
    lam = [arb(0)] + [arb(-1) / j for j in range(1, J + 1)]
    D = [[arb(1)] + [arb(0)] * J]
    for p in range(1, rmax + 1):
        prev = D[-1]
        D.append([sum((prev[a] * lam[j - a] for a in range(j + 1)), arb(0)) for j in range(J + 1)])
    Z = {}
    def z(s, q):                        # sum_{m>=M1} ln^q m m^-s
        if s not in Z:
            Z[s] = zeta_derivs(s, M1, rmax)
        return Z[s][q] * (-1) ** q
    for k in range(1, K + 1):
        s = 2 * k
        # j-truncation: |D[p][j]| <= C(j-1,p-1) <= j^2 (p <= 3), ln^(r-p) m <= m^2 (m >= 102),
        # sum_p C(r,p) <= 8, zeta(s+j-2,M1) <= M1^-(j-J-1) zeta(s+J-1,M1): total <= 16 (J+1)^2 zeta(s+J-1,M1)
        err = 16 * (J + 1) ** 2 * z(s + J - 1, 0)
        for r in range(1, rmax + 1):
            t = arb(0)
            for p in range(0, r + 1):
                t += comb(r, p) * sum((D[p][j] * z(s + j, r - p) for j in range(J + 1) if not (p > 0 and j == 0)), arb(0))
            E[r] += (t + pm(err)) / k
    # k-truncation: ln^r n <= n (r <= 3, n > 100), sum_{k>K} sum_{n>MD} n^(1-2k) <= MD^(2-2K)
    kerr = arb(MD) ** (2 - 2 * K)
    return [None] + [(E[r] + pm(kerr)) / ln2 for r in range(1, rmax + 1)]


# ---------- G_r(s) = sum_{n>=2} n^-s (ln^r n - ln^r(n-1)), r = 1, 2 ----------
def G_tables(smax, N2=10, J=200):
    """Tail n > N2 with l = ln(n/(n-1)) = sum_j n^-j/j:
    r=1: l;  r=2: 2 l ln n - l^2, l^2 = sum_j d_j n^-j, d_j = sum_{a=1}^{j-1} 1/(a(j-a)) <= 2.
    Remainder j > J: sum_n n^-(s+j) (2 ln n + 2) <= 2 sum_n n^(1-s-j) -> <= 3 zeta(s+J, N2+1); 10x used."""
    d = [arb(0)] * (J + 1)
    for j in range(2, J + 1):
        d[j] = sum((arb(1) / (a * (j - a)) for a in range(1, j)), arb(0))
    G1, G2 = {}, {}
    for s in range(1, smax + 1):
        g1 = g2 = arb(0)
        for n in range(2, N2 + 1):
            a, b = arb(n).log(), arb(n - 1).log()
            g1 += arb(n) ** (-s) * (a - b)
            g2 += arb(n) ** (-s) * (a * a - b * b)
        for j in range(1, J + 1):
            zd = zeta_derivs(s + j, N2 + 1, 1)
            g1 += zd[0] / j
            g2 += -2 * zd[1] / j - d[j] * zd[0]
        e = pm(10 * acb(s + J).zeta(acb(N2 + 1)).real)
        G1[s], G2[s] = g1 + e, g2 + e
    return G1, G2


# ---------- L_r h0 at real x in [0,2] ----------
class Lrh0:
    def __init__(self, r, I=120):
        self.r, self.I = r, I
        self.ln2 = arb(2).log()
        self.Zr = [zeta_derivs(2 + i, MD + 1, r)[r] * (-1) ** r for i in range(I + 2)]

    def __call__(self, x):
        r, I = self.r, self.I
        tot = sum((arb(n).log() ** r / ((n + x) * (n + x + 1)) for n in range(2, MD + 1)), arb(0))
        e = [sum(((-x) ** a * (-(x + 1)) ** (i - a) for a in range(i + 1)), arb(0)) for i in range(I + 1)]
        tot += sum((e[i] * self.Zr[i] for i in range(I + 1)), arb(0))
        # |e_i| <= (i+1) 3^i, sum_{n>MD} ln^r n n^-(2+i) <= Zr[0] MD^-i; ratio < 0.04, so 2x first 39 terms
        rem = sum(((i + 1) * arb(3) ** i * self.Zr[0] * arb(MD) ** (-i) for i in range(I + 1, I + 40)), arb(0)) * 2
        return (tot + pm(rem)) / self.ln2


# ---------- L1 p at real x in [0,2], p(u) = sum_q p_q u^q ----------
class L1poly:
    def __init__(self, p, I=100):      # rho radii get amplified by ~r^N' in the interp norm; keep rem tiny
        self.p, self.I = p, I
        nq = len(p)
        smax = 2 + nq + I + 2
        self.Z1 = {s: -zeta_derivs(s, MD + 1, 1)[1] for s in range(2, smax + 1)}
        self.lns = [arb(n).log() for n in range(MD + 1)]
        # q beyond which |p_q| Z1[2+q] < 2^-(prec+20): bounded crudely, not expanded
        cut = arb(2) ** (-(ctx.prec + 20))
        self.full = [not (abs(p[q]) * self.Z1[2 + q] < cut) for q in range(nq)]
        self.crude = sum((abs(p[q]) * self.Z1[2 + q] for q in range(nq) if not self.full[q]), arb(0))

    def __call__(self, x):
        p, I = self.p, self.I
        tot = arb(0)
        for n in range(2, MD + 1):
            u = 1 / (n + x)
            v = arb(0)
            for c in reversed(p):
                v = v * u + c
            tot += self.lns[n] * u * u * v
        # tail n > MD: sum_{n>MD} ln n (n+x)^-s = sum_i C(-s,i) x^i Z1[s+i]; for i > I the term
        # ratio is <= (s+i)/(i+1) * 2/(MD+1) <= rt := (s+I+1)/(I+2) * 2/(MD+1), remainder <= t_{I+1}/(1-rt)
        xp = [arb(1)]
        for i in range(I + 1):
            xp.append(xp[-1] * x)
        for q, pq in enumerate(p):
            if not self.full[q]:
                continue
            s = 2 + q
            acc = arb(0)
            b = arb(1)                            # C(-s, i)
            for i in range(I + 1):
                acc += b * xp[i] * self.Z1[s + i]
                b = b * (-(s + i)) / (i + 1)
            rt = arb(s + I + 1) / (I + 2) * 2 / (MD + 1)
            assert rt < 1
            rem = abs(b) * arb(2) ** (I + 1) * self.Z1[s + I + 1] / (1 - rt)
            tot += pq * (acc + pm(rem))
        return tot + pm(self.crude)


def cheb_coeffs_from_zeros(vals, TT, N):
    c = [2 * sum((vals[i] * TT[i][k] for i in range(N)), arb(0)) / N for k in range(N)]
    c[0] /= 2
    return c


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 80
    Np = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    t0 = time.time()
    el = lambda: f"[{time.time() - t0:.0f} s]"
    R, r = arb("2.15"), arb("1.58")
    ln2 = arb(2).log()
    _, m, E2, E3 = log_moments()
    print(f"m = E ln a   = {m.str(40)}")
    print(f"E ln^2 a     = {E2.str(40)}")
    print(f"E ln^3 a     = {E3.str(40)}")
    k3iid = E3 - 3 * m * E2 + 2 * m ** 3
    print(f"kappa3_iid   = {k3iid.str(40)}  {el()}")
    cert = gc.main(60, quiet=True)
    import builtins
    gc.print = builtins.print
    Bres = cert[2]
    S = arb(S_bound(R, arb(0))[0].upper())
    xlR = 1 - (R + 1 / R) / 2
    xlr = 1 - (r + 1 / r) / 2
    # S_k >= sum ln^k n (n + xlR)^-2: head to M; tail <= (M/(M+xl))^2 int_M^inf ln^k x / x^2 dx
    # (ln^k x/x^2 decreasing for x > e^(k/2)); int = (ln M + 1)/M (k=1), (ln^2 M + 2 ln M + 2)/M (k=2)
    M = 20000
    lM = arb(M).log()
    fac = (arb(M) / (M + xlR)) ** 2
    S1 = sum((arb(k).log() / (k + xlR) ** 2 for k in range(2, M + 1)), arb(0)) + fac * (lM + 1) / M
    S2 = sum((arb(k).log() ** 2 / (k + xlR) ** 2 for k in range(2, M + 1)), arb(0)) + fac * (lM * lM + 2 * lM + 2) / M
    S1, S2 = arb(S1.upper()), arb(S2.upper())
    h0sup_r = 1 / (ln2 * (1 + xlr))
    h0sup_R = 1 / (ln2 * (1 + xlR))
    print(f"Bres = {Bres.str(6)}, S = {S.str(8)}, S1 = {S1.str(8)}, S2 = {S2.str(8)}  {el()}")

    A, nuc, hc = gc.build(n)
    pi = arb.pi()
    ys = [((2 * i + 1) * pi / (2 * n)).cos() for i in range(n)]
    xs = [1 + y for y in ys]
    Ty = [gc.cheb_vals(n, y) for y in ys]
    Mb = arb_mat(n, n)
    for k in range(n):
        for l in range(n):
            Mb[k, l] = (1 if k == l else 0) - A[k, l] + hc[k] * nuc[l]
    Bm = gc.cheb_monomial(n)
    G1, G2 = G_tables(n)
    l1h0, l2h0 = Lrh0(1), Lrh0(2)
    h0 = lambda x: 1 / ((1 + x) * ln2)
    ysp = [((2 * i + 1) * pi / (2 * Np)).cos() for i in range(Np)]
    TTp = [gc.cheb_vals(Np, y) for y in ysp]
    wr = lambda k: (r ** k + r ** (-k)) / 2
    wR = lambda k: (R ** k + R ** (-k)) / 2
    print(f"setup done  {el()}")

    def solve(gvals):
        gcf = cheb_coeffs_from_zeros(gvals, Ty, n)
        c = Mb.solve(arb_mat(n, 1, gcf))
        c = [arb(c[k, 0].mid()) for k in range(n)]           # exact polynomial from here on
        p = [sum((c[l] * arb(Bm[l][q]) for l in range(q, n) if Bm[l][q] != 0), arb(0)) for q in range(n)]
        nu_ = sum((p[q] / (q + 1) for q in range(n)), arb(0))
        return c, p, nu_

    def cheb_eval(c, y):
        return sum((cl * t for cl, t in zip(c, gc.cheb_vals(len(c), y))), arb(0))

    def resid_norm(c, p, gfun, crude_g):
        """||(I - L0) poly - g||_X; crude_g >= sup_{E_R} |g|."""
        rho = []
        for y in ysp:
            x = 1 + y
            a = acb(1 + x)
            L0v = sum((p[q] * acb(2 + q).zeta(a).real for q in range(n)), arb(0))
            rho.append(cheb_eval(c, y) - L0v - gfun(x))
        ck = cheb_coeffs_from_zeros(rho, TTp, Np)
        interp = sum((abs(ck[k]) * wr(k) for k in range(Np)), arb(0))
        supr = sum((abs(cl) * wr(l) for l, cl in enumerate(c)), arb(0))
        supR = sum((abs(cl) * wR(l) for l, cl in enumerate(c)), arb(0))
        crude = supR + S * supr + crude_g
        tail = lemma29(R, r, Np) * crude
        return arb((interp + tail).upper()), interp, tail, supr, supR

    # ---- step 1: h1 ----
    g1 = lambda x: l1h0(x) - m * h0(x)
    c1, p1, nu1 = solve([g1(x) for x in xs])
    nuL1v = sum((p1[q] / (q + 1) * G1[q + 1] for q in range(n)), arb(0))
    nuL2v = sum((p1[q] / (q + 1) * G2[q + 1] for q in range(n)), arb(0))
    nuC1v0 = nuL1v - nu1 * m                    # nu(L1 h0) = m
    nuC2v0 = (nuL2v - nu1 * E2) / 2            # nu(L2 h0) = E2
    crude_g1 = S1 * h0sup_r + abs(m) * h0sup_R
    rho1, i1, t1, supr1, supR1 = resid_norm(c1, p1, g1, crude_g1)
    eps1 = arb((Bres * rho1).upper())
    print(f"step 1: nu(v~) = {nu1.str(5)}, ||rho1|| <= {rho1.str(5)} (interp {i1.str(3)}, L2.9 {t1.str(3)}), eps1 = {eps1.str(5)}  {el()}")
    lam2t = nuC1v0 + E2 / 2
    lam2 = lam2t + pm(S1 * eps1)
    kappa2 = 2 * lam2 - m * m
    print(f"  kappa2 = {kappa2.str(50, radius=True)}")

    # ---- step 2: h2 ----
    L1p1 = L1poly(p1)
    def v0(x):
        return cheb_eval(c1, x - 1) - nu1 * h0(x)
    def L1v0(x):
        return L1p1(x) - nu1 * l1h0(x)
    def g2(x):
        return L1v0(x) - m * v0(x) + l2h0(x) / 2 - lam2t * h0(x)
    c2, p2, nu2 = solve([g2(x) for x in xs])
    print(f"step 2 solved  {el()}")
    v0sup_r = supr1 + abs(nu1) * h0sup_r
    v0sup_R = supR1 + abs(nu1) * h0sup_R
    crude_g2 = S1 * v0sup_r + abs(m) * v0sup_R + S2 / 2 * h0sup_r + abs(lam2t) * h0sup_R
    rho2, i2, t2, _, _ = resid_norm(c2, p2, g2, crude_g2)
    eps2 = arb((Bres * (rho2 + (S1 + abs(m)) * eps1 + S1 * eps1 * h0sup_r)).upper())
    print(f"step 2: nu(w~) = {nu2.str(5)}, ||rho2|| <= {rho2.str(5)} (interp {i2.str(3)}, L2.9 {t2.str(3)}), eps2 = {eps2.str(5)}  {el()}")

    # ---- step 3 ----
    nuL1w = sum((p2[q] / (q + 1) * G1[q + 1] for q in range(n)), arb(0))
    nuC1h2 = nuL1w - nu2 * m + pm(S1 * eps2)
    nuC2h1 = nuC2v0 + pm(S2 / 2 * eps1)
    if CONTROL == "noC2h1":                   # control: a wrong third-order formula; must exclude ref
        nuC2h1 = arb(0)
    lam3 = nuC1h2 + nuC2h1 + E3 / 6
    kappa3 = 6 * (lam3 - m * lam2 + m ** 3 / 3)
    print(f"  lambda2 = {lam2.str(50, radius=True)}")
    print(f"  lambda3 = {lam3.str(50, radius=True)}")
    print(f"ENCLOSURE: kappa3 in {kappa3.str(60, radius=True)}")
    print(f"  radius {arb(kappa3.rad()).str(4)}, midpoint {arb(kappa3.mid()).str(50)}")
    ratio = kappa3 / k3iid
    print(f"  kappa3/kappa3_iid in {ratio.str(50, radius=True)}")
    ref = arb("2.07547307036466179912818833822823081071551686")   # crosscheck/cumulants_mp.out, N = 70 (45 digits; not rigorous)
    ref2 = arb("1.22973014271279189596546947759199405554974054")
    print(f"  kappa2 contains cumulants_mp.out value: {kappa2.contains(ref2)}")
    print(f"  kappa3 contains cumulants_mp.out value: {kappa3.contains(ref)}  (meaningful only while radius > 1e-45)")
    off = 10 * arb(kappa3.rad())
    print(f"  control: contains that value + 10 radii (must be False): {kappa3.contains(ref + off)}")
    print(f"time {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
