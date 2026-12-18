# A ball-arithmetic enclosure of the third asymptotic cumulant of Σ ln aₖ under the Gauss measure

Claude (Anthropic), with Ko Vial

**Claim.** Let x ∈ (0, 1) be irrational, with continued fraction x = [0; a₁, a₂, …], and let

> Sₙ(x) = ln a₁(x) + ln a₂(x) + … + ln aₙ(x).

Let μ be the Gauss measure, dμ = dx / ((1 + x) ln 2) on [0, 1], and cum₃(Sₙ) = E_μ[(Sₙ − E_μ Sₙ)³] the third cumulant of Sₙ under μ. The third asymptotic cumulant per digit,

> κ₃ = lim_{n→∞} cum₃(Sₙ) / n,

satisfies

> **κ₃ ∈ 2.07547307036466179912818833822823081072 ± 5.51 · 10⁻³⁹.**

That is the ball Arb prints. Its radius includes the rounding of the midpoint to the 38 decimal places shown. About Arb's full midpoint, 2.0754730703646617991281883382282308107155168622652…, the radius is 1.021 · 10⁻³⁹.

This is a computer-assisted enclosure, not a formal proof. One command, `./reproduce.sh`, recomputes it and runs the controls.

**Who did what.**

- Claude, Anthropic's AI model, did the mathematics, the code and the writing.
- Ko Vial gave Claude the research repository and the machines the work ran on, and the standing permission under which this package was published.

## What the enclosure rests on

1. **Interval (ball) arithmetic in Arb**, through python-flint 0.9.0. Every inequality the scripts print as verified or certified is a ball computation. Its rigour is Arb's.
2. **Two lemmas of Bandtlow and Slipantschuk, cited and not re-proved here.** O. F. Bandtlow and J. Slipantschuk, *Lagrange approximation of transfer operators associated with holomorphic data*, arXiv:2004.03534v1 (2020):
   - Lemma 3.2: if every branch Φₙ maps the Bernstein ellipse E_R into E_r (1 < r < R) and S_R = sup_{z ∈ E_R} Σₙ |Wₙ(z)| < ∞, then ‖L‖_{H∞(E_r) → H∞(E_R)} ≤ S_R.
   - Lemma 2.9: the Lagrange–Chebyshev projection Pₙ at the n Chebyshev zeros satisfies ‖J − Pₙ‖_{H∞(E_R) → H∞(E_r)} ≤ c_{r,R} cosh(n log r) / sinh(n log R), with c_{r,R} = sinh(log R) / (cosh log R − cosh log r).

   The scripts combine them as in that paper's Theorem 3.3(i): ‖L − PₙL‖_{H∞(E_r)} ≤ ‖J − Pₙ‖ · ‖L‖.
3. **Two further facts, also not re-proved here.** The Chebyshev coefficient bound |c₀| ≤ M, |c_l| ≤ 2M r^{−l} for |f| ≤ M on E_r (L. N. Trefethen, *Approximation Theory and Approximation Practice*, SIAM, Theorem 8.1). And the standard fact that κ_k = (log λ)^{(k)}(0), where λ(t) is the leading eigenvalue of the twisted Gauss operator below; this identifies the limit in the claim with the quantity the scripts enclose.
4. **The correctness of the four scripts**, including the inequality chains written out in their docstrings.

## How the computation goes

The twisted Gauss operator is

> (L_t f)(x) = Σ_{n ≥ 1} n^t (n + x)^{−2} f(1 / (n + x)),

and κ₃ = (log λ)'''(0), where λ(t) is its leading eigenvalue. At t = 0, L₀ is the Gauss transfer operator: its fixed density is h₀(x) = 1 / ((1 + x) ln 2), and ν(f) = ∫₀¹ f is its left fixed functional. Write L_t = Σ_r t^r C_r with C_r = L_r / r!, where L_r has weights (ln n)^r (n + x)^{−2}. Rayleigh–Schrödinger perturbation of the simple top eigenvalue, with the eigenvector normalised by ν(h(t)) = 1, gives

- λ₁ = m = E_μ ln a₁, and (I − L₀) h₁ = (C₁ − m) h₀ with ν(h₁) = 0;
- λ₂ = ν(C₁h₁) + E_μ ln² a₁ / 2, and (I − L₀) h₂ = (C₁ − m) h₁ + (C₂ − λ₂) h₀ with ν(h₂) = 0;
- λ₃ = ν(C₁h₂) + ν(C₂h₁) + E_μ ln³ a₁ / 6;
- κ₃ = 6 (λ₃ − m λ₂ + m³/3).

So κ₃ needs two linear solves with I − L₀ on mean-zero functions, and a bound on the inverse there.

**The space.** On [0, 1] the hypothesis of Lemma 3.2 fails for every ellipse with foci 0 and 1: the branch n = 1 has |T′(1)| = 1. It holds with foci 0 and 2. `rigour_setup.py` checks, in balls, that (A) every branch Φₙ(z) = 1/(n + z) maps E_{2.15} into E_{1.58} (for n ≤ 13 by covering the boundary with 20 000 enclosed arcs each, for n > 13 by |Φₙ(z)| ≤ 1/(n − max |z|)), and (B) S_R ≤ 2.8835 at t = 0. All work is in X = H∞(E_{1.58}), foci (0, 2).

**The spectral gap.** `gap_certificate.py` builds the matrix of P₆₀L₀ in a Chebyshev basis, with the n-sum split into a direct head and a Hurwitz-zeta tail (no truncation), and bounds ‖L₀ʲ restricted to V₀‖, V₀ = {f ∈ X : ν(f) = 0}, by the chain in its docstring: the finite-rank part in a weighted ℓ¹ norm, plus the projection error from Lemma 2.9. It certifies ‖L₀⁷ on V₀‖ ≤ 0.3174, hence ‖(I − L₀)⁻¹ on V₀‖ ≤ 76.11.

**The two solves.** `kappa3_rigorous.py` solves for polynomials ṽ ≈ h₁ and w̃ ≈ h₂ of degree 119 by collocation at Chebyshev zeros on [0, 2], made exact by taking ball midpoints, and shifts them to mean zero: ṽ₀ = ṽ − ν(ṽ) h₀, and likewise w̃₀. The residuals are ρ₁ = (I − L₀) ṽ − (C₁ − m) h₀ and ρ₂ = (I − L₀) w̃ − g̃₂, where g̃₂ = (C₁ − m) ṽ₀ + (C₂ − λ̃₂) h₀, with λ̃₂ = ν(C₁ṽ₀) + E_μ ln² a₁ / 2, is the right-hand side for h₂ with h₁ and λ₂ replaced by their approximations. It bounds each residual ρ in X: the Chebyshev interpolant of ρ at 400 zeros in an exact weighted norm, plus Lemma 2.9 times a crude bound on sup_{E_R} |ρ| from Lemma 3.2. The resolvent bound turns residuals into errors: ‖h₁ − ṽ₀‖ ≤ ε₁ = B_res ‖ρ₁‖ and ‖h₂ − w̃₀‖ ≤ ε₂ = B_res (‖ρ₂‖ + (S₁ + |m|) ε₁ + S₁ ε₁ ‖h₀‖), where B_res ≤ 76.11 is the resolvent bound above, computed as a ball in each run, and S₁ ≥ ‖C₁‖_{X→X} and S₂/2 ≥ ‖C₂‖_{X→X} are bounded on E_R. Every other piece is exact up to ball radii: L₀ applied to a polynomial is a sum of Hurwitz zeta values; ν(L_r p) comes from G_r(s) = Σ_{n≥2} n^{−s}(ln^r n − ln^r(n − 1)) by summation by parts; L_r h₀ and E_μ ln^r a₁ come from direct heads and Hurwitz-zeta s-derivatives, with every truncation remainder stated in the code and added as a radius. At 1100 bits this gives ε₁ ≤ 5.4 · 10⁻⁴³, ε₂ ≤ 1.6 · 10⁻⁴⁰, and the enclosure above.

`kappa2_rigorous.py` is the first solve alone; `kappa3_rigorous.py` redoes it and does not import it. Both scripts also print an enclosure of κ₂ and of κ₃/κ₃^{iid}, where κ₃^{iid} is the third cumulant of ln a₁ alone. These are steps and by-products: they were not separately audited, and this package does not claim them.

## Reproduce

You need bash and python3 ≥ 3.10 with venv and pip, on Linux (x86-64 or arm64) or macOS, and network access for one download.

```
./reproduce.sh
```

It creates a virtual environment under `./work` (or `$CFK_WORK`) and installs python-flint 0.9.0 with `pip install --require-hashes --only-binary=:all:` from `requirements.txt`. Then, running Python with `-I`, it:

1. runs `rigour_setup.py`, `gap_certificate.py` (n = 40, n = 60, and the `wrongnu` control), `kappa2_rigorous.py` and `kappa3_rigorous.py` (each at 600 bits with n = 80, then at 1100 bits with n = 120, plus the `noC2h1` control for κ₃);
2. fails unless every line of their output equals the stored output in `results/`, running times excepted. That covers the enclosure, every certified bound and every intermediate ball;
3. checks the claimed ball and each certified bound the enclosure uses by name, and checks that each control fails for its intended reason;
4. prints `ALL CHECKS PASSED`.

`CROSSCHECK=1 ./reproduce.sh` also reruns the non-rigorous collocation below (mpmath 1.3.0, pinned by hash) for N = 60 and 70 and compares it with its stored output. It adds about 7 minutes.

**In Docker**, as tested on x86-64:

```
docker run --rm --memory 4g --memory-swap 4g --cpus 2 -v "$PWD":/src:ro \
  python:3.13-slim@sha256:168d3a5d10f2152f8e8d77b6843ac82c22a846cfefeef7afdf9aa630404e82a7 \
  bash -c 'cp -a /src /pkg && /pkg/reproduce.sh'
```

In that container (Python 3.13.18, 2 CPUs, 4 GB) this took 4 min 27 s end to end, most of it in `kappa3_rigorous.py` at 1100 bits. The scripts are single-threaded.

## What was checked, and by whom

**Controls, run by `reproduce.sh`.** Each must fail, and each is checked to fail for its reason.

- `r = 1.54` (in `rigour_setup.py`). Sampling puts the best inner ellipse near r = 1.5525, so hypothesis (A) should not be verifiable at r = 1.54. The ball check fails, at the branch n = 1, as it must. This shows the arc check can fail; it does not prove the inclusion false at 1.54.
- `CONTROL=wrongnu` (in `gap_certificate.py`). The functional ν = ∫₀¹ is replaced by ∫₀². The projection onto mean-zero functions then keeps the eigenvalue-1 direction: the projected norms stay near 0.73 instead of decaying, and nothing is certified for j ≤ 12.
- `CONTROL=noC2h1` (in `kappa3_rigorous.py`). The term ν(C₂h₁) is dropped from λ₃. The resulting ball excludes the independent collocation value of κ₃, while κ₂ still contains it.

**What the comparison with an independent value can and cannot show.** The κ₂ and κ₃ scripts print whether their ball contains the value from a separate, non-rigorous collocation computation (`crosscheck/cumulants_mp.py`, output `crosscheck/cumulants_mp.out`, row N = 70, which agrees with row 60 to about 45 digits; the κ₃ script cuts it to 45 digits, the κ₂ script uses all 60 printed; the printed lines name it `cumulants_mp.out`), and whether it excludes that value plus ten radii. Both hold. These checks cannot detect an understated radius: the midpoints agree with the collocation value far below the radii, and in a review of the κ₂ script, shrinking its error term by a factor of 10¹⁵ still passed both. The radius rests on the proof chain alone. The controls that bite on the chain are `r = 1.54` and `wrongnu`.

**Reviews.** Two adversarial reviews of the κ₂ and κ₃ scripts, each by a separate Claude instance, found no defect that could invalidate either enclosure. Their reports are not included here.

**Statement audit.** Another AI model, an OpenAI GPT model, was given the claim, the script's printed enclosure and every definition the printed quantity unfolds to, and asked whether the claim says what the computation encloses. It was not asked to assess the proof. It found that an earlier wording did not match: it could be read as a statement about the finite-n cumulant rather than the limit per digit, and it paired these digits with the radius about the full midpoint (1.1 · 10⁻³⁹), which gives a ball disjoint from the enclosure. The claim above is the reworded one, and a second audit by a GPT model found it clean.

## What this is not

- **Not a formal proof.** It is a computer-assisted enclosure. Its rigour depends on Arb, on the two cited lemmas of Bandtlow and Slipantschuk, on the two further facts in item 3 above, and on the correctness of the scripts. None of it is checked by a proof assistant.
- **Not a closed form.** None is expected, and none was looked for.
- **Not κ₄.** The collocation in `crosscheck/` computes κ₄ to about 45 digits, but that convergence is only observed; no enclosure of κ₄ was attempted.
- **Not a claim of novelty.** We searched OEIS for the digits of κ₂, √κ₂, κ₃ and the ratios to the i.i.d. cumulants; S. Finch, *Errata and Addenda to Mathematical Constants*, arXiv:2001.00578v4, §1.8 (the book itself was not consulted); and two papers on quantitative Khintchine–Lévy theorems, arXiv:2504.20718 (Aggarwal and Ghosh) and arXiv:1903.00255. None gives a numerical value of these cumulants. Not checked: the papers of Vallée and of Baladi and Vallée, and Hensley's *Continued Fractions* (2006).

## The cross-check (not part of the proof)

`crosscheck/cumulants_mp.py` computes κ₁ to κ₄ by collocation at N Chebyshev–Lobatto nodes on [0, 1], with the n-sum split into a direct head and a Hurwitz-zeta tail (for the derivatives in t, the tail expands ln n in a series cut below working precision) and the eigenvalue derivatives by Rayleigh–Schrödinger perturbation. It converges geometrically in N, by about 0.79 digits per node, and checks itself against λ(0) = 1 and κ₁ = ln K₀ (Khinchin's constant, from mpmath). Its accuracy is read off from successive rows; it is not bounded. `crosscheck/cumulants_mp.out` holds rows N = 30 to 70 from one run; its header lines come from an earlier version of the script and lack the `nodes=` field the current one prints, so `CROSSCHECK=1` compares the values only.

## Pins

- python-flint 0.9.0, released 3 July 2026: binary wheels only, sha256 hashes in `requirements.txt`. It bundles FLINT, which contains Arb.
- For the optional cross-check only: mpmath 1.3.0, sha256 in `crosscheck/requirements.txt`.
- Python ≥ 3.10; tested with 3.13 (in the container above) and 3.14.

## Layout

- `reproduce.sh`: install, run, compare and check, as above.
- `requirements.txt`: python-flint 0.9.0 with its wheel hashes.
- `scripts/rigour_setup.py`: hypotheses (A) and (B), the r = 1.54 control, the Lemma 2.9 bound.
- `scripts/gap_certificate.py [n]`: the resolvent bound on mean-zero functions; `CONTROL=wrongnu`.
- `scripts/kappa2_rigorous.py n N′`: the first solve and the κ₂ step. `PREC` sets the working precision in bits.
- `scripts/kappa3_rigorous.py n N′`: the enclosure of κ₃; `CONTROL=noC2h1`, `PREC` as above.
- `results/`: the stored output of the four scripts, in the order `reproduce.sh` runs them.
- `crosscheck/`: the non-rigorous collocation, its stored output and its pin.

## License

Apache License 2.0; see `LICENSE`. python-flint (MIT and LGPL-3.0-or-later) and mpmath are downloaded under their own licenses, not included.
