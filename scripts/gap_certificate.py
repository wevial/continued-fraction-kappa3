#!/usr/bin/env python3
"""
gap_certificate.py

A ball-arithmetic (Arb, python-flint 0.9.0) upper bound for the contraction of the
Gauss transfer operator L0 on mean-zero functions, in X = H^inf(E_r),
E_r the Bernstein ellipse with foci 0 and 2 and r = 1.58:

    ||L0^j restricted to V0||_X <= alpha,    V0 = { f in X : int_0^1 f = 0 }.

It gives
||(I - L0)^{-1} on V0|| <= sum_{i<j} ||L0^i|V0|| / (1 - alpha), which a
rigorous kappa2 and kappa3 need.

Inputs taken as proved elsewhere (see README.md / rigour_setup.py):
  * (A) Phi_n(E_R) inside E_r, R = 2.15, and (B) S = S_R <= 2.8834, both verified
    in balls by rigour_setup.py; hence ||L0||_{X->X} <= ||L0||_{H(E_r)->H(E_R)} <= S
    (Bandtlow-Slipantschuk Lemma 3.2).
  * eps = ||L0 - P_n L0||_X <= c_{r,R} cosh(n log r)/sinh(n log R) * S
    (their Lemma 2.9 + Thm 3.3(i)), P_n = interpolation at the n Chebyshev
    zeros mapped to [0,2].
  * int_0^1 L0 f = int_0^1 f (L0 is the Perron-Frobenius operator of the Gauss
    map for Lebesgue measure), and |int_0^1 f| <= ||f||_X since [0,1] lies in E_r.
  * Chebyshev coefficients: |c_0| <= M, |c_l| <= 2 M r^-l if |f| <= M on E_r
    (Trefethen, ATAP Thm 8.1), and sup_{E_r} |T_l| = (r^l + r^-l)/2.

The chain (f in V0, ||f||_X <= 1; p = P_n L0 f, a polynomial; A = matrix of
P_n L0 on polynomials of degree < n in the basis T_l(x-1); Q = I - h nu^T/nu(h),
h = P_n h0, nu = int_0^1; ||.||_w the weighted l1 norm with weights w_l =
(r^l + r^-l)/2, so ||p||_X <= ||p||_w <= K_n ||p||_X):
  ||L0^j f - (P_n L0)^j f|| <= j eps (S + eps)^(j-1)
  (P_n L0)^j f = A^(j-1) p,  ||p||_X <= S + eps,  |nu(p)| = |nu((P_n - I) L0 f)| <= eps
  p = Q p + (nu(p)/nu(h)) h
  ||A^(j-1) Q p||_X <= ||A^(j-1) Q||_w K_n (S + eps)
  ||A^(j-1) h||_X  <= ||A^(j-1)||_w ||h||_w
  => alpha_j = K_n (S+eps) ||A^(j-1) Q||_w + eps ||A^(j-1)||_w ||h||_w / |nu(h)| + j eps (S+eps)^(j-1).

The matrix A is exact up to ball radii. The n-sum is split into a direct head
m <= MD, and a tail that uses T_l(u - 1) = sum_q b_lq u^q (integer b_lq)
and sum_{m>MD} (m+x)^-(2+q) = zeta(2+q, MD+1+x) (Arb's Hurwitz zeta), with no truncation.

Run: python3 -I gap_certificate.py [n]   (timing printed)
     CONTROL=wrongnu python3 -I gap_certificate.py   (must not certify)
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # sibling modules under python3 -I
from flint import arb, acb, arb_mat, ctx, fmpz
from rigour_setup import S_bound, check_A

ctx.prec = 320
R_, r_ = arb("2.15"), arb("1.58")
CONTROL = os.environ.get("CONTROL")   # "wrongnu": nu = int_0^2 instead of int_0^1; must NOT certify
MD = 60


def cheb_vals(n, y):
    out = [arb(1), y]
    for _ in range(2, n):
        out.append(2 * y * out[-1] - out[-2])
    return out[:n]


def cheb_monomial(n):
    """b[l][q]: T_l(u - 1) = sum_q b[l][q] u^q, exact integers."""
    # T_l(y) monomial coefficients, then substitute y = u - 1
    T = [[fmpz(1)], [fmpz(0), fmpz(1)]]
    for l in range(2, n):
        a = [fmpz(0)] + [2 * c for c in T[l - 1]]
        for i, c in enumerate(T[l - 2]):
            a[i] -= c
        T.append(a)
    from math import comb
    B = []
    for l in range(n):
        b = [fmpz(0)] * (l + 1)
        for k, c in enumerate(T[l][:l + 1]):
            if c == 0:
                continue
            for q in range(k + 1):     # (u-1)^k = sum_q C(k,q) u^q (-1)^(k-q)
                b[q] += c * comb(k, q) * (-1) ** (k - q)
        B.append(b)
    return B


def build(n):
    pi = arb.pi()
    ys = [((2 * i + 1) * pi / (2 * n)).cos() for i in range(n)]
    xs = [1 + y for y in ys]
    Ty = [cheb_vals(n, y) for y in ys]
    Bm = cheb_monomial(n)
    Vals = [[arb(0)] * n for _ in range(n)]
    for i, x in enumerate(xs):
        row = Vals[i]
        for m in range(1, MD + 1):
            u = 1 / (m + x)
            T = cheb_vals(n, u - 1)
            wgt = u * u
            for l in range(n):
                row[l] += wgt * T[l]
        a = acb(MD + 1 + x)
        Z = [acb(2 + q).zeta(a).real for q in range(n)]
        for l in range(n):
            row[l] += sum((arb(Bm[l][q]) * Z[q] for q in range(l + 1) if Bm[l][q] != 0), arb(0))
    def coeffs(vals):
        c = [2 * sum((vals[i] * Ty[i][k] for i in range(n)), arb(0)) / n for k in range(n)]
        c[0] /= 2
        return c
    cols = [coeffs([Vals[i][l] for i in range(n)]) for l in range(n)]
    A = arb_mat(n, n)
    for l in range(n):
        for k in range(n):
            A[k, l] = cols[l][k]
    # nu_l = int_{-1}^{0} T_l(y) dy, exact
    def intT(l, y):
        if l == 0:
            return y
        if l == 1:
            return y * y / 2
        T = cheb_vals(l + 2, arb(y))
        return (T[l + 1] / (l + 1) - T[l - 1] / (l - 1)) / 2
    nu = [intT(l, 0) - intT(l, -1) for l in range(n)]
    if CONTROL == "wrongnu":
        nu = [intT(l, 1) - intT(l, -1) for l in range(n)]
    ln2 = arb(2).log()
    h = coeffs([1 / ((1 + x) * ln2) for x in xs])
    return A, nu, h


def wnorm(B, w, n):
    best = arb(0)
    for l in range(n):
        s = sum((abs(B[k, l]) * w[k] for k in range(n)), arb(0)) / w[l]
        best = arb(max(best.upper(), s.upper()))
    return best


def main(n=None, quiet=False):
    """Returns (j, alpha_j, resolvent bound) or None. Prints unless quiet."""
    global print
    if quiet:
        print = lambda *a, **k: None
    n = n or (int(sys.argv[1]) if len(sys.argv) > 1 else 40)
    t0 = time.time()
    A, nu, h = build(n)
    t1 = time.time()
    r, R = r_, R_
    okA, msgA = check_A("2.15", "1.58", K=20000)     # hypothesis (A), re-verified here
    assert okA, msgA
    S = arb(S_bound(R, arb(0))[0].upper())           # ball upper bound for S_R
    lR, lr = R.log(), r.log()
    eps = lR.sinh() / (lR.cosh() - lr.cosh()) * (n * lr).cosh() / (n * lR).sinh() * S
    eps = arb(eps.upper())
    w = [(r ** l + r ** (-l)) / 2 for l in range(n)]
    Kn = 1 + sum((1 + r ** (-2 * l) for l in range(1, n)), arb(0))
    nuh = sum((a * b for a, b in zip(nu, h)), arb(0))
    hw = sum((abs(c) * wl for c, wl in zip(h, w)), arb(0))
    Q = arb_mat(n, n)
    for k in range(n):
        for l in range(n):
            Q[k, l] = (1 if k == l else 0) - h[k] * nu[l] / nuh
    Av = arb_mat(n, 1, h)
    res = A * Av - Av
    print(f"n = {n}, r = 1.58, R = 2.15, (A) re-verified, S <= {S.str(8)}{', CONTROL=' + CONTROL if CONTROL else ''}; matrix built in {t1 - t0:.0f} s")
    print(f"  eps = ||L0 - P_n L0|| <= {eps.str(4)}")
    print(f"  K_n = {Kn.str(6)},  nu(h) = {nuh.str(20)},  ||h||_w = {hw.str(6)}")
    print(f"  max |A h - h| (coefficients) <= {max(abs(res[k, 0]).upper() for k in range(n))}")
    print(f"  max ball radius in A: {max(A[k, l].rad() for k in range(n) for l in range(n))}")
    M = Q            # A^(j-1) Q
    Apow = arb_mat(n, n)
    for k in range(n):
        Apow[k, k] = 1
    certified = None
    alphas = [arb(1)]            # alphas[i] >= ||L0^i restricted to V0||
    for j in range(1, 13):
        MQ = wnorm(M, w, n)
        MA = wnorm(Apow, w, n)
        alpha = Kn * (S + eps) * MQ + eps * MA * hw / abs(nuh) + j * eps * (S + eps) ** (j - 1)
        alpha = arb(alpha.upper())
        print(f"  j = {j:2d}: ||A^(j-1)Q||_w <= {MQ.str(4)}, ||A^(j-1)||_w <= {MA.str(4)}, "
              f"alpha_j = bound on ||L0^j|V0|| <= {alpha.str(4)}")
        alphas.append(arb(min(alpha.upper(), (S ** (j)).upper())))   # also ||L0^j|| <= S^j
        if certified is None and alpha < 1:
            certified = (j, alpha)
        M = A * M
        Apow = A * Apow
    if certified:
        j, a = certified
        print(f"CERTIFIED: ||L0^{j} on V0||_(H^inf(E_1.58)) <= {a.str(4)} < 1")
        res = sum(alphas[:j], arb(0)) / (1 - a)
        print(f"  hence ||(I - L0)^-1 on V0|| <= (sum_(i<{j}) min(alpha_i, S^i)) / (1 - alpha_{j}) <= {arb(res.upper()).str(4)}")
        print(f"time {time.time() - t0:.0f} s")
        return j, a, arb(res.upper())
    else:
        print("not certified for j <= 12")
    print(f"time {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
