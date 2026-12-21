# A growing window for the prime-tail Legendre dictionary

[Littlewood's fixed-rank dictionary](https://github.com/eliottcassidy2000/math/blob/d5bad1eeb02c2cb9391275de63f44ce42490eb8b/research/littlewood-mrb-prime-tail-legendre-orthogonal-tower.md) extends to a growing bank of the *original*, unmodified prime probes. Write
    Z_P(f)=√(P log P) Σ_(p>P) ε_p p^(-1) f(P/p)
with independent fair signs. Set η(P)=sup_(x≥P) |θ(x)/x−1|. On all polynomial reads of degree <r at once, the variance satisfies
    |Var Z_P(f) − ||f||²₂| ≤ E(P,r) ||f||²₂,
    E(P,r)=12r²η(P)+(1+2 log r)/log P,
where the L² norm is Lebesgue on [0,1]. The bound is multiplicative on successive residual variances as well. In particular r=⌊exp(c√log P)⌋ works for every c<1/6, by [Visser's explicit Chebyshev bound](https://arxiv.org/abs/2211.00840). For this window all unit linear combinations of the r Legendre probes have asymptotically standard Gaussian characteristic functions, uniformly over the projection direction at each fixed test frequency. The claim is not total variation for a growing vector.

## Recover the carrier before bounding its error

Define μ=P Σ_(p>P) (log p)/p² δ_(P/p) and w(u)=log P/(log P−log u), with w(0)=0. The original variance measure is w μ, not μ. Partial summation of θ(x)=x+O(η(P)x), over primes p≥P/u and always p>P, yields
    |μ([0,u])−u| ≤ 3η(P)u.
This follows from one endpoint error η(P)P/(P/u) and the integral of 2η(P)P/x² on [P/u,∞). The appropriate left/right choice at a prime endpoint obeys the same θ bound by continuity of x. Thus replacing μ by uniform measure in a bounded-variation test costs at most 3η(P) times the endpoint magnitude plus total variation.

For the orthonormal shifted Legendre polynomials L_j, |L_j(u)|≤√(2j+1), and ||L_j'||²₂=2(2j+1)j(j+1), by the usual Legendre derivative integral. The sum of these derivative norms squared for j<r is r²(r²−1). Cauchy–Schwarz therefore gives ||f||∞≤r||f||₂ and ||f'||₂≤r²||f||₂. For the test wf² with w monotone from 0 to 1, the endpoint term is at most r²||f||²₂, variation from w at most r²||f||²₂, and variation from f² at most 2||f||₂||f'||₂. The combined cost is ≤12η(P)r²||f||²₂.

The deterministic difference between w and 1 has a much smaller cost than using the sup norm directly. With ||f||₂=1, the probability measure f²du assigns at most min(1,r²e^(−t)) to u<e^(−t). Integrate that tail to get E_f[−log u]≤1+2 log r. As 1−w≤(−log u)/log P, this gives the second error term.

## Orthogonal legs and the scalar Gaussian test

If E<1, the squared distance to every polynomial subspace in the variance norm lies between 1−E and 1+E times its Lebesgue counterpart, by taking the infimum of the same norm inequalities over identical affine translates. Hence the nth normalized monomial read, indexed from n=1, has residual variance in the interval
    (1±E) / binom(2n−2,n−1)^2
uniformly for n≤r. Small output legs are controlled in relative error, not buried under an absolute bound on each Gram entry.

For any unit vector of Legendre coefficients, use ||f||∞≤r and p>P to bound each individual sign coefficient by r√(log P/P). Total variance is 1+O(E); at fixed frequency, the log-cosine expansion gives characteristic-function log equal to −t²/2+O_t(E+r² log P/P), once E≤1. In the asserted window both errors vanish. The result concerns named polynomial probes of the prime sign bank. It does not identify the higher probes as terms in the original nonlinear MRB twist or say anything about dependence of consecutive primes.
