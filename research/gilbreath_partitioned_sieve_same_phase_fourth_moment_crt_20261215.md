# A direct CRT moment for the partitioned Gilbreath sieve

The [first fixed-phase count](https://github.com/eliottcassidy2000/math/blob/610b3291d6daae8a838e898e18333e20d8e5a948/research/gilbreath_many_logarithmic_actual_composite_exit_panels_20261215.md) used a large ordinary divisor moment, so its proof imposed the extra restriction W≪X^(1/2^(4k)). The [all-unused-phase construction](https://github.com/eliottcassidy2000/math/blob/05ce581a43fd891b4f3c01eb2e40823a601e8684/research/gilbreath_composite_exit_guard_height_count_all_unused_phases_20261215.md) inherits that restriction. Expanding the actual sieve weight on its own pre-sieved progression avoids it and makes the dependence explicit. It does not make the partitioned positive-mass theorem uniform in growing k.

## Fourth moment of the unsquared divisor sum

Use the [Banks–Freiberg–Maynard setup, (4.15)–(4.22)](https://arxiv.org/pdf/1404.5094#page=10), allowing its possible omitted prime B_*. The phase b mod W is reduced for all h_i. Each nonzero coefficient λ(d_1,…,d_k) in the divisor sum L(x) has squarefree d_i, avoids B_*, and satisfies product_i d_i≤R=X^δ. Let Λ=max |λ|. On this phase all relevant divisor factors are greater than w, because W precludes all other small primes and the weights omit B_*. Moreover each such prime divides at most one of x+h_1,…,x+h_k: all the prime divisors of h_i−h_j are at most w. These are the two structural inputs.

Expand |L|^4, bounding signs by absolute values. For each four-tuple of contributing divisor vectors, let D be the product of all primes used. It is squarefree, coprime to W, at most R⁴, and has all prime factors >w. Each prime of D can be assigned to at most one shift coordinate i; within that coordinate it occupies a nonempty subset of the four replicas. Thus there are at most (15k)^ω(D) labeled expansions for it. The CRT gives exactly one residue modulo WD for each surviving assignment, and hence at most X/(WD)+1 starts. Therefore
```
Σ_phase |L(x)|⁴ ≤ Λ⁴ (X/W+R⁴) E,
E = ∏_(w<p≤R⁴) (1+15k/p).
```
In the error term use 1≤R⁴/D for D≤R⁴. Finite cutoffs, residue choices, and skipped divisors only decrease this upper bound. If WR⁴≤X, the moment is at most 2Λ⁴(X/W)E. The restriction is now 4δ+log W/log X≤1, a size restriction on the support, not an exponential-in-k restriction on ε.

## Good starts and disjointness across all free phases

Assume the signed partitioned score g≤k gives mass Σ_phase g(x)L(x)² ≥ A(X/W)B^(-k), with A>0 and B=(φ(W)/W)log X. Cauchy–Schwarz gives at least
```
A² (X/W) B^(-2k)/(2 k² Λ⁴ E)
```
positive-score starts on that phase when WR⁴≤X. This displays what a growing-parameter version would have to control, without assuming the lower bound for varying k. With fixed parameters BFM supply it and allow 4δ+ε<1 by choosing small fixed δ,ε. The Mertens bounds in [their section 5](https://arxiv.org/pdf/1404.5094#page=18) give E at most a constant times (log X/log w)^(15k) for fixed k, and B comparable to log X/log w.

In the partial protection phase W₀, all *free extensions* share one residue class modulo W₀. For the prime-offset construction log W₀=(1+o(1))Y: all primes at most Y are fixed except the k candidates and at most one exceptional prime, while the few fresh marked primes contribute O((log Y)²). Thus W₀>Y for growing Y, so all their protected windows are already disjoint, even across different extension phases. No extra greedy thinning factor Y is needed. Free primes exceed Y/2. For each of them at most k residues are forbidden; with fixed k, the legal fraction is at least a constant times (log Y/log w)^k by Mertens and Σ_(p>Y/2)1/p²=o(1). Combining the two gives, in the stated two-composite-exit geometry and for fixed r, a lower count of order at least
```
(X/W₀) · (log w/log X)^(17k) · (log Y/log w)^k
```
up to an r- and test-function-dependent constant. This is not a conditional frequency or an estimate at the wall from 2.

Crucially the main conditional step is still the partitioned mass with prescribed group occupancy. Sharpening this upper moment does not supply that estimate when the core-length target grows; it removes a separate obstruction to counting once that mass is established.
