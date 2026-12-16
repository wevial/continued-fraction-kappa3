#!/usr/bin/env python3
"""
rigour_setup.py

First rigorous ingredients for enclosing kappa2 and kappa3, in Arb ball
arithmetic (python-flint 0.9.0). Every inequality printed as VERIFIED is a
ball-arithmetic proof of that inequality. The script is not a Lean proof, but it
is not a sampled estimate either.

Setting: Bernstein ellipses with foci 0 and 2 (centre 1, half-focal distance 1):
    E_rho = { z : |z| + |z - 2| < rho + 1/rho }.
Gauss branches Phi_n(z) = 1/(n+z), weights W_n(z) = n^t (n+z)^-2.
Bandtlow-Slipantschuk (arXiv 2004.03534) need
  (A) Phi_n(E_R) inside E_r for all n >= 1, some 1 < r < R, and
  (B) S_R = sup_{z in E_R} sum_n |W_n(z)| < infinity;
then L maps H^inf(E_r) to H^inf(E_R) with norm <= S_R (their Lemma 3.2), and the
Lagrange-Chebyshev projection error is explicit (their Lemma 2.9).

(A) For each n <= n0, the boundary curve of E_R is covered by K arcs; each arc
    is enclosed in a complex ball; 1/(n+ball) is enclosed by Arb; the upper bound of
    |w| + |w-2| must be < r + 1/r. The image of a boundary curve bounds the image
    region (Phi_n is a Moebius map with its pole -n outside E_R), and E_r is
    convex, so the boundary check covers the whole region. For n > n0,
    |Phi_n(z)| <= 1/(n - zmax), and |w| + |w-2| <= 2 + 2|w|.
(B) For real t in [-tau, tau] the bound is |W_n| <= n^tau / dist(-n, E_R)^2, and for
    an external point on the major axis the nearest point of the ellipse is
    the vertex, so dist(-n, E_R) >= n + xl, where xl = 1 - (R + 1/R)/2 is the
    leftmost point. This script bounds sum n^tau (n+xl)^-2 by a direct sum
    plus an integral tail.
Control: the same check with r slightly below the sampled optimum must FAIL.

Run: python3 -I rigour_setup.py   (a few seconds)
"""
import math, time
from flint import arb, acb, ctx

ctx.prec = 128


def check_A(R, r, K=4000, n0=None):
    R, r = arb(R), arb(r)
    lim = r + 1 / r
    zmax = 1 + (R + 1 / R) / 2               # max |z| on E_R (rightmost point)
    # n0: beyond it the crude bound suffices; need 2 + 2/(n - zmax) < lim
    gap = lim - 2
    if not gap > 0:
        return False, "r too small"
    n0 = n0 or int(math.ceil(float((2 / gap + zmax).upper()))) + 1
    worst = arb(0)
    for n in range(1, n0 + 1):
        for k in range(K):
            th0 = arb(2 * k) * arb.pi() / K
            th1 = arb(2 * k + 2) * arb.pi() / K
            thm = (th0 + th1) / 2
            e = acb(thm.cos(), thm.sin())
            zc = 1 + (R * e + 1 / (R * e)) / 2
            # |dz/dtheta| <= (R + 1/R)/2, so the arc lies within this radius of zc
            rad = (R + 1 / R) / 2 * (th1 - th0) / 2
            z = zc + acb(arb(0, rad.upper()), arb(0, rad.upper()))
            w = 1 / (n + z)
            s = abs(w) + abs(w - 2)
            if not s < lim:
                return False, f"fails at n={n}, arc {k}: |w|+|w-2| in {s.str(5)} vs {lim.str(5)}"
            worst = worst.union(s) if k or n > 1 else s
    tail = 2 + 2 / (n0 + 1 - zmax)
    if not tail < lim:
        return False, "tail bound fails"
    return True, f"n <= {n0} by {K} arcs each (max |w|+|w-2| <= {arb(worst.upper()).str(6)}), n > {n0} by 2+2|w| <= {tail.str(6)}; limit r+1/r = {lim.str(6)}"


def S_bound(R, tau, M=2000):
    R = arb(R)
    xl = 1 - (R + 1 / R) / 2
    assert xl > -1
    head = sum(arb(n) ** tau / (n + xl) ** 2 for n in range(1, M + 1))
    # tail: n^tau (n+xl)^-2 <= n^(tau-2) (n/(n+xl))^2 <= n^(tau-2) * (M/(M+xl))^2 for xl<0;
    # sum_{n>M} n^(tau-2) <= int_M^inf x^(tau-2) dx = M^(tau-1)/(1-tau)
    tail = (arb(M) / (M + xl)) ** 2 * arb(M) ** (arb(tau) - 1) / (1 - arb(tau))
    return head + tail, xl


def lemma29(R, r, n):
    R, r = arb(R), arb(r)
    lR, lr = R.log(), r.log()
    c = lR.sinh() / (lR.cosh() - lr.cosh())
    return c * (n * lr).cosh() / (n * lR).sinh()


if __name__ == "__main__":
    t0 = time.time()
    R, r = "2.15", "1.58"
    ok, msg = check_A(R, r, K=20000)
    print(f"(A) R={R}, r={r}: {'VERIFIED' if ok else 'NOT verified'}: {msg}")
    ok2, msg2 = check_A(R, "1.54", K=20000)
    print(f"(A) control R={R}, r=1.54 (below the sampled optimum 1.5525): {'VERIFIED' if ok2 else 'fails as it should'}: {msg2}")
    for tau in ("0", "0.1"):
        S, xl = S_bound(R, arb(tau))
        print(f"(B) R={R}, |Re t| <= {tau}: leftmost point {xl.str(6)}, S_R <= {arb(S.upper()).str(6)}")
    S0 = S_bound(R, arb(0))[0]
    for n in (40, 85, 150, 250):
        e = lemma29(R, r, n) * S0
        print(f"    Lemma 2.9 x S_R: ||L - P_n L|| on H^inf(E_r) <= {arb(e.upper()).str(3)}  (n = {n})")
    print(f"time {time.time() - t0:.0f} s")
