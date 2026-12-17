# The Hardy–Littlewood triangle bound as a fixed-window variance curvature

The [optimal triangle-deficit tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) encodes the twin count A(x)=#{p≤x: p,p+2 prime} against B(x)=floor(S∫₂ˣ dt/log²t), where S=2∏_(p>2)(1−(p−1)^−2). It has Δ=|A−B|(|A−B|+1)/2 and order N=2(A+B)+3. The target Δ=o(N²) is equivalent to A∼B. The reductions below do not prove either arithmetic input.

## 1. Another concrete analytic target: the second difference of three short-interval variances

For H=1,2,3 define the ordinary centered second moment
```
V_H(X) = Σ_(1≤n≤X) (Σ_(0≤j<H) Λ(n+j) − H)² .
```
Then
```
V_3(X) − 2 V_2(X) + V_1(X)
    = 2 Σ_(n≤X) Λ(n)Λ(n+2) − 4ψ(X) + 2X + O(log² X).
```
Consequently the **open fixed-window curvature estimate**
```
V_3(X) − 2 V_2(X) + V_1(X) = 2(S−1) X + o(X)
```
is necessary and sufficient for the Hardy–Littlewood triangle-deficit bound. This is a specific open short-interval moment estimate, not the usual mesoscopic prime-variance asymptotic and not a consequence of single-prime GRH.

Indeed, with C_h(X)=Σ_(n≤X)Λ(n)Λ(n+h), expanding gives
```
V_H(X)=H C_0(X)+2Σ_(1≤h<H)(H−h) C_h(X)−2H² ψ(X)+H²X+O_H(log² X).
```
Shifting the endpoint of any sum by at most H costs O_H(log² X). The second difference cancels the diagonal and the entire lag-one correlation exactly up to that error. Only lag two and the known centering remain. Use ψ(X)=X+o(X). Pairs where at least one Λ input is a higher prime power total O(√X log³X), and partial summation gives the equivalence between C_2(X)∼SX and A(X)∼S∫₂ˣdt/log²t. For example, on prime pairs the weight log p log(p+2) is asymptotic to (log p)²; partial summation works in both directions, while the higher-power bound is o(X).

This also explains a tempting dead end. A leading asymptotic for V_H at fixed H only resolves its scale X log X. The target here is the X term of its curvature. Even errors o(X log X) in all three separate leading-order variances need not be o(X) after combining. Single-residue discrepancies, or just the usual much longer interval variance, do not supply the needed fixed-lag coefficient.

## 2. A signed integrated route, and the sharp quantitative price of unsigned averaging

Two further equivalent targets are
```
∫₂ˣ (A(t)−B(t)) dt = o(X²/log² X),
∫_(X/2)^(2X) Δ(t) dt/t = o(X²/log⁴ X).
```
The first retains the sign but permits cancellation in the integral. For fixed η>0, take differences of that integral at X and (1±η)X. After division by ηX, the signed discrepancy averages to o(B(X)) on either adjacent interval. Monotonicity of A sandwiches A(X) between those two averages of A. The reference B varies by O(ηB(X))+O(1). Thus A(X)−B(X)=o(B(X)) by first taking X large, then η small. The reverse implication is immediate by integration and the growth of B.

The second uses the actual nonnegative triangle read. Write U=B(X), δ=|A(X)−B(X)|, and M_X=U^−2∫_(X/2)^(2X) Δ(t)dt/t. There are constants (independent of A and X) such that, for δ≥4,
```
M_X ≳ (δ/U)² min(δ/U,1),
δ ≲ 1 + U (M_X^(1/3)+M_X^(1/2)).
```
A positive discrepancy can only be diluted by growth of B as we move forward, since A is nondecreasing. A negative discrepancy is protected in the same way moving backward. On the appropriate side an interval of length cX min(δ/U,1) therefore retains at least half the discrepancy, by the derivative bound O(1/log² X) of the unfloored reference and a rounding loss of at most one. Integrating its square proves the estimate. In particular one does not need a bound at every arithmetic height if an appropriately localized averaged bound is available. The converse is uniform on each dyadic-sized window once the pointwise o-estimate holds.

The small-M cubic exponent is sharp at this level of information: on a synthetic nondecreasing count follow B, make a jump of δ, then hold the count fixed until B catches up. For 1≪δ≪B(X) the protected interval has length comparable to δ log² X and the integrated squared discrepancy is comparable to δ³/B(X) on the log clock. Replacing the jump by δ consecutive unit arrivals costs only O(δ) length, negligible compared with δ log² X, and gives the same example for a count with at most one arrival per integer. This is not a prime model.

The localized average above is not an unrestricted logarithmic-density assertion. A global average over a growing log clock can discard a succession of increasingly sparse bad dyadic intervals. Also a sieve upper bound alone, even with any constant factor, cannot control the deficit's missing lower direction: A=0 still meets every such upper bound and gives Δ/N² approaching 1/8 in the score-lift identity.

## How the archive transfers

- [Pooled triangle logarithmic GRH test](https://github.com/eliottcassidy2000/math/blob/d9684a9a298f91b7f324e54c543bac89e890b33e/research/dirichlet-grh-pooled-triangle-deficit-log-average.md) motivates averaging the square. Its L-function pole argument is not used here; twin counts give a positive counting measure and the relevant Tauberian input is monotonicity.
- [Positive interpolation on sparse Dedekind boards](https://github.com/eliottcassidy2000/math/blob/34507b5ab5c4fe3db40aad945b89a0c12566bdb4/research/dedekind-grh-power-sparse-tournament-boards-by-positive-divided-differences.md) motivates separating signed smoothing from the pointwise target. The simple one-sided sandwich here supplies no estimate on the smoothed twin count.
- [The registered versus unsigned prime-lag comparison](https://github.com/eliottcassidy2000/math/blob/99d34f42d2bd7013ac2ce4efb6b39725735f1baf/research/weil-gilbreath-dyadic-parity-fixed-progression-counts-small-gaps.md) explains why a one-point residue histogram does not see a named correlation. Here the necessary two-site statistic is at arithmetic distance two, not the prime-index lag in Gilbreath.
- For the classical von Mangoldt formulation see [Teräväinen's thesis](https://users.utu.fi/jopete/wp-content/uploads/sites/195/2018/08/PhD_thesis_Teravainen.pdf). The curvature identity above is a direct expansion. Nothing here assumes a two-point Hardy–Littlewood conjecture in order to state the equivalence.

## Follow-up: the sharp square-root loss for a signed integral board

In the notation of §2 put F(x)=∫₂ˣD(t)dt, D=A−B, and J_X=sup_(X/2≤t≤2X)|F(t)|/[X B(X)]. The same protective interval then gives
```
J_X ≳ (δ/B(X)) min(δ/B(X),1),
δ ≲ 1+B(X)(J_X^(1/2)+J_X).
```
Indeed D has a single sign and magnitude at least δ/2 on that interval, so the signed difference of the two endpoint values of F is at least δ/2 times the interval length, regardless of cancellations elsewhere. The jump-and-hold counting clock shows the square-root exponent is sharp for this black-box input. Thus a signed first-integral certificate loses a square root in recovery, not the cube root of a local mean of the unsigned triangle deficit. The two are different observations.

If desired, at integer X run a second score compiler on the integer J(X)=Σ_(n≤X)(A(n)−B(n)). Its positive stream is the weighted arrival count Σ_(p≤X,p+2 prime)(X−p+1) rather than the unweighted count, and its negative stream is the summed reference. The original target is equivalent to the second board having deficit o(X⁴/log⁴ X): the score-square identity gives exactly the signed first-integral criterion after removing the square, and step endpoints change the integral by at most O(|D(X)|+1)=O(X), negligible at this normalization. This is a *new observable* computed from the signed history; it cannot in general be recovered by merely summing the old unsigned deficits. No asymptotic for that new weighted arrival count is assumed. Compare the independently derived [moving-octave unsigned thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797541246696539) and [microscopic variance thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797541263547529) for the overlapping results, and the [long-divisor Möbius reduction](https://github.com/eliottcassidy2000/math/blob/f6f7f84292ef943cc1d94c66daf221c865441dcf/research/hardy-littlewood-triangle-deficit-mobius-long-divisor-tail.md) for an arithmetic rather than Tauberian target.
