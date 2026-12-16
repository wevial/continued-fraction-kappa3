#!/usr/bin/env python3
"""
cumulants_mp.py  (NOT part of the proof: a non-rigorous cross-check)

Asymptotic cumulants of S_n = sum_{k<=n} ln a_k (a_k the continued-fraction
partial quotients of a Gauss-random x) to high precision.

    kappa_m = d^m/dt^m log lambda(t) at t = 0,

lambda(t) the leading eigenvalue of the twisted Gauss transfer operator

    (L_t h)(x) = sum_{n>=1} n^t (n+x)^{-2} h(1/(n+x)).

kappa_1 = ln K0 (Khinchin); kappa_2 is the CLT variance constant.

Method
  * Collocation at N Chebyshev-Lobatto nodes on [0,1]: h is represented by
    its interpolating polynomial p(u) = sum_m c_m u^m (c = V^{-1} h).
  * Matrices A_r = d^r/dt^r (collocated L_t) at t = 0, r = 0..R, exactly:
      A_r[i,j] = sum_{n<=N0} (ln n)^r (n+x_i)^-2 l_j(1/(n+x_i))        (direct)
               + sum_m Vinv[m,j] * T_r(m+2, x_i)                         (tail)
    T_r(s,x) = sum_{n>N0} (ln n)^r (n+x)^-s, from Hurwitz zeta derivatives
    at a = N0+1+x after writing ln n = ln(n+x) + ln(1 - x/(n+x)) and expanding
    the second log to KT terms (ratio x/(n+x) <= B/(N0+1)).
    No truncation in the u-expansion of the polynomial: it has degree N-1.
  * Derivatives of lambda by Rayleigh-Schroedinger perturbation of the simple
    top eigenvalue of A(t) = sum_r A_r t^r / r!; exact through order R because
    lambda^(k)(0) depends only on A^(r)(0), r <= k.
  * Cumulants from log lambda(t) as a power series.

The only discretization is N (collocation) and KT (tail expansion); compare
rows with different N to read off the accuracy. Checks: lambda(0) = 1 and
kappa_1 = ln K0 (mpmath.khinchin, computed independently by mpmath).

Run:  python3 -I cumulants_mp.py 60 70   (mpmath 1.3.0; about 7 minutes)
"""
import os, sys, time
import mpmath as mp

R = 4          # highest cumulant
N0 = int(os.environ.get("N0", 100))   # direct n-sum cutoff (env N0 to vary)
# Collocation interval [0, B] and node family. Default: Lobatto points on [0,1].
# NODES=zeros B=2 is the Bandtlow-Slipantschuk setting (Chebyshev zeros; the
# ellipse hypothesis holds with foci (0,2), fails with foci (0,1)).
B = int(os.environ.get("B", 1))
NODES = os.environ.get("NODES", "lobatto")


def build(N, dps):
    mp.mp.dps = dps
    if NODES == "lobatto":
        xs = [B * (1 - mp.cos(mp.pi * i / (N - 1))) / 2 for i in range(N)]
        bw = [(-1) ** i * (mp.mpf(1) / 2 if i in (0, N - 1) else 1) for i in range(N)]
    else:   # Chebyshev zeros
        th = [(2 * i + 1) * mp.pi / (2 * N) for i in range(N)]
        xs = [B * (1 - mp.cos(t)) / 2 for t in th]
        bw = [(-1) ** i * mp.sin(t) for i, t in enumerate(th)]
    V = mp.matrix(N, N)
    for i in range(N):
        for m in range(N):
            V[i, m] = xs[i] ** m
    Vinv = mp.inverse(V)      # Vinv[m, j]: coeff of u^m in cardinal l_j
    logs = [None] + [mp.log(n) for n in range(1, N0 + 1)]
    KT = int(dps / mp.log10(mp.mpf(N0 + 1) / B)) + 5   # ratio x/(n+x) <= B/(N0+1)
    A = [mp.matrix(N, N) for _ in range(R + 1)]
    for i in range(N):
        x = xs[i]
        # direct part
        for n in range(1, N0 + 1):
            y = 1 / (n + x)
            w2 = y * y
            hit = [j for j in range(N) if y == xs[j]]   # y = 1 at n = 1, x = 0
            if hit:
                lv = [mp.mpf(j == hit[0]) for j in range(N)]
            else:
                terms = [bw[j] / (y - xs[j]) for j in range(N)]
                den = mp.fsum(terms)
                lv = [t / den for t in terms]
            lp = mp.mpf(1)
            for r in range(R + 1):
                f = w2 * lp
                for j in range(N):
                    A[r][i, j] += f * lv[j]
                lp *= logs[n]
        # tail part: series of L^p, L = ln(1 - x u) = -sum x^k u^k / k
        Lser = [mp.mpf(0)] + [-(x ** k) / k for k in range(1, KT + 1)]
        Lpow = [[mp.mpf(1)] + [mp.mpf(0)] * KT]
        for p in range(1, R + 1):
            prev = Lpow[-1]
            Lpow.append([mp.fsum(prev[a] * Lser[k - a] for a in range(0, k))
                         if k > 0 else mp.mpf(0) for k in range(KT + 1)])
        a = N0 + 1 + x
        Z = {}
        for sig in range(2, N + 2 + KT):
            for q in range(R + 1):
                Z[sig, q] = (-1) ** q * mp.zeta(sig, a, q)
        for r in range(R + 1):
            T = []
            for m in range(N):
                s = m + 2
                tot = mp.mpf(0)
                for q in range(r + 1):
                    d = Lpow[r - q]
                    tot += mp.binomial(r, q) * mp.fsum(d[k] * Z[s + k, q] for k in range(KT + 1) if d[k] != 0)
                T.append(tot)
            for j in range(N):
                A[r][i, j] += mp.fsum(Vinv[m, j] * T[m] for m in range(N))
    return A


def top_pair(A0, iters):
    N = A0.rows
    v = mp.matrix([1] * N)
    w = mp.matrix([1] * N)
    At = A0.T
    lam = mp.mpf(0)
    for _ in range(iters):
        v = A0 * v
        lam = v[0]
        v = v / v[0]
        w = At * w
        w = w / w[0]
    s = sum(w[k] * v[k] for k in range(N))
    w = w / s
    return lam, v, w


def cumulants(N, dps):
    A = build(N, dps)
    fact = [mp.factorial(r) for r in range(R + 1)]
    C = [A[r] / fact[r] for r in range(R + 1)]
    iters = int(dps / 0.5) + 20        # |lambda_2/lambda_1| ~ 0.30
    lam0, v0, w0 = top_pair(C[0], iters)
    N_ = C[0].rows
    B = C[0] - lam0 * mp.eye(N_) + v0 * w0.T
    lam = [lam0]
    vs = [v0]
    for k in range(1, R + 1):
        lk = mp.fsum((w0.T * (C[r] * vs[k - r]))[0] for r in range(1, k + 1))
        lam.append(lk)
        rhs = mp.matrix(N_, 1)
        for r in range(1, k + 1):
            rhs += lam[r] * vs[k - r] - C[r] * vs[k - r]
        vs.append(mp.lu_solve(B, rhs))
    # log of power series: g = log(lam), g' = lam'/lam
    g = [mp.log(lam[0])] + [mp.mpf(0)] * R
    for k in range(1, R + 1):
        g[k] = (k * lam[k] - mp.fsum(j * g[j] * lam[k - j] for j in range(1, k))) / (k * lam[0])
    kap = [g[k] * fact[k] for k in range(R + 1)]
    return lam0, kap


if __name__ == "__main__":
    Ns = [int(a) for a in sys.argv[1:]] or [20, 30, 40, 50, 60]
    t00 = time.time()
    for N in Ns:
        dps = 2 * N + 40
        t0 = time.time()
        lam0, kap = cumulants(N, dps)
        mp.mp.dps = 70
        print(f"N={N} N0={N0} nodes={NODES} on [0,{B}] dps={dps}  ({time.time() - t0:.0f} s)")
        print(f"  lambda0 - 1        = {mp.nstr(lam0 - 1, 5)}")
        print(f"  kappa1 - ln K0     = {mp.nstr(kap[1] - mp.log(mp.khinchin), 5)}")
        for m in range(1, R + 1):
            print(f"  kappa{m} = {mp.nstr(kap[m], 60)}")
        sys.stdout.flush()
    print(f"total {time.time() - t00:.0f} s")
