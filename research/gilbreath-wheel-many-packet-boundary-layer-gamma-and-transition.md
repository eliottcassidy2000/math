# Many surviving alternating-wheel packets: Gamma overlap and a second transition

[Euler's one-packet boundary law](https://github.com/eliottcassidy2000/math/blob/84a7af156b66bd7f857290ddcb1c5812a93b8621/research/gilbreath-wheel-one-packet-boundary-layer-exact-overlap.md) detects the threshold (p-m\asymp\sqrt m). For a residual family of many primes, there is another threshold: whether the optimal testing tilt reaches the edge (s=1). These results concern CRT wheel sampling, not actual prime occurrence or the existence of primes in particular short intervals.

Use any even or odd alternating band of length (2m+e), e∈{0,1}, with the amplitude already sieving out every middle prime except the named residual packets. The fixed low primes and amplitude-dividing primes contribute no likelihood variation. In a residual packet put (j=p-m), (N=2j-e) and (W=j(j-e)+p-2). The singular zero-step gap has weight p−2, and the regular gaps have two copies of each weight 1,…,j−1 and one additional weight j if e=0. Under the uniform gap law U the probability of a local phase is 1/N. The start-weighted gap law J gives it probability w/W. Their overlap is (1-\operatorname{TV}(U,J)=\mathbb E_U\min(1,L)), with local likelihood (L_i=N_i w_i/W_i) and global (L=\prod L_i).

## A fixed number of packets: the exact Gamma curve

Suppose there are finitely many residual packets. For each with j staying fixed let (\beta_i=1/(2j_i-e)), and let β be their product, equal to 1 if none stay fixed. At each such packet J concentrates on the singular phase, whose U probability is β_i. For the remaining r packets let (j_i\to\infty), (j_i/\sqrt m\to t_i\in[0,\infty]), and define

    A = product_i [2 t_i²/(1+t_i²)],

with the endpoint at infinity interpreted as 2. The singular phases of these growing packets have vanishing probability under U. On their regular parts the likelihoods converge to independent uniforms on ([0,2t_i²/(1+t_i²)]). Therefore the exact limiting overlap is

    E min(β, A exp(−Z)),     Z ~ Gamma(r, rate 1),

taking Z=0 when r=0. The formula includes A=0. If r≥1 and A≤β it simplifies to A/2^r. If A>β and c=log(A/β), it equals

    β Pr(Gamma(r,1) ≤ c) + (A/2^r) Pr(Gamma(r,2) > c).

Indeed, conditioning the fixed packets on their single surviving singular phase puts their U mass at β and their J mass at 1. The log of a regular uniform likelihood subtracts an independent rate-one exponential. Integrating at c and using (e^{-z}d\Gamma(r,1)(z)=2^{-r}d\Gamma(r,2)(z)) gives the formula. The one-packet layer is recovered at r=1 and β=1.

## Growing number of critical or far packets

Now let the number r of residual primes grow without bound. Suppose every (j_i≥c_0\sqrt m) for one fixed (c_0>0), and assume the mean logarithmic scale converges:

    a_i = N_i j_i/W_i,      (1/r) sum_i log a_i → ℓ.

In particular (-\infty<\ell≤\log 2). Then the exact overlap exponent per surviving prime is

    −(1/r) log (1−TV) → 
      log 2 − ℓ                  for ℓ≤1/2,
      ℓ − 1 − log ℓ              for 1/2≤ℓ≤log 2.

The constants match at the junction. Taking ℓ=log 2 gives the [usual far-packet testing exponent](https://github.com/eliottcassidy2000/math/blob/b8e52910f1eae159bdf3112fbe99152b74e0456c/research/gilbreath-alternating-wheel-exact-testing-error-exponent.md). If all (j_i/\sqrt m\to t) uniformly, the new tilt threshold is at (\log(2t²/(1+t²))=1/2), or (t=\sqrt{e^{1/2}/(2-e^{1/2})}). This differs from the single-packet kink at t=1.

**Moment upper bound.** For any fixed (0≤s<1), the regular contributions to (\mathbb E_{U_i} L_i^s) equal (a_i^s(1/(1+s)+o(1))) uniformly over i by a Riemann sum. The singular contribution is at most (N_i^{s-1}=o(1)). The regular scale is bounded away from zero by the lower bound on (j_i/\sqrt m). Thus the normalized log moment tends to

    Λ(s)=sℓ−log(1+s).

The inequality min(1,L)≤L^s gives the upper bound on overlap by minimizing over (0≤s<1). If ℓ>1/2 the minimizing tilt is interior at (s_*=1/\ell−1). Under that tilt, fixed moments on either side and (\Lambda'(s_*)=0) force (|\log L|≤\delta r) with probability tending to one. On that event (\min(1,L)/L^{s_*}≥e^{-\delta r}), giving the matching lower exponent.

**Why the boundary tilt still has a matching lower bound.** If ℓ≤1/2, taking s up to 1 in the upper bound yields exponent ℓ−log 2 for the overlap. The actual first moment is 1, so one must not substitute s=1 into the limiting moment formula. Instead restrict to the event that all packets take regular phases. Its J probability is (exp((\ell-\log 2+o(1))r)), since each regular mass is (a_i(1/2+o(1))). Conditional on this event the phases are independent and the regular scaled weight (w_i/j_i) has the discrete size-biased uniform law. Its mean log tends uniformly to (int_0^1 2x\log x\,dx=-1/2), and the log variance is uniformly bounded. Consequently ((1/r)\log L) concentrates at (ell-1/2≤0) under this conditional J. If (log L≤\delta r), then (min(1,L)/L≥e^{-\delta r}). This gives the desired lower bound after letting δ→0. The rare singular mass causes the first-moment discontinuity but cannot improve the asymptotic exponent of the overlap on this side.

The formula makes explicit why the ordinary full-wheel bias rate cannot be applied to a residual set selected very close to the cutoff. The surviving packets, not just their count, determine which tilt regime is visible. Related archive distinctions are [Pell versus Paley rows with the same Hamming mass](https://github.com/eliottcassidy2000/math/blob/5ff409e83bb070ca7c00e9470cfde3d0fe2d96e7/05-knowledge/results/nemenyi_collatz27_moore_row_hamming_elliptic_pell_20261212.md), [the integral simplex monodromy clock versus its transient distribution](https://github.com/eliottcassidy2000/math/blob/d73bdc1eb898bdd1d58268a2f3a7ad9aa0aeb431/05-knowledge/results/nim39_fraction_dynamics_20261110/MONODROMY.md), and [the Sudoku stack quotient's fourfold joint fiber](https://github.com/eliottcassidy2000/math/blob/3eda4c347dde4d1fb2dbf01c697f233d222352b1/research/sudoku-169-stack-quotient-four-adaptive-trit-repair.md). They similarly distinguish a coarse count from the marked joint distribution, not from actual prime data.
