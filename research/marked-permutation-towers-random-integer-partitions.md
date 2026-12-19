# Random one-level partition marks have height two with probability 1/6

Continue [the exact one-level tower classification](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md). Sample an **integer** partition uniformly among the p(n) partitions of n. Parts are one-level marks and height counts strict stages. This is not uniform sampling of labelled set partitions.

Let A be the number of singleton marks. Height two occurs iff A=a≥2 and part size a occurs exactly once. Thus the ordinary generating function is exactly
```
P(q)(1−q) Σ_(a≥2) q^(2a)(1−q^a)
 = P(q) [q^4/(1+q) − q^6/(1+q+q²)].
```
Fixing a costs a copies of the 1 and one copy of part a, and excludes additional copies of both. In particular the exact a-summand count is Dp(n−2a)−Dp(n−3a), where Dp(j)=p(j)−p(j−1), p(j)=0 for j<0.

Put t=π/√(6n). For every fixed compact x interval in [0,∞), the first-term [Rademacher expansion with remainder](https://www.math.ucla.edu/~pak/papers/LogConcave27.pdf) gives
```
Dp(n−ba)/p(n) = t [ exp(−bta)+O(n^(−1/2)) ],  b=2,3, ta bounded.
```
Indeed the first term is a differentiable function of n, with logarithmic derivative π/√(6n)+O(1/n) and exponentially small relative remainder. Expand around n over O(√n) shifts, then take the one-step difference using that derivative rather than subtracting two leading asymptotic equivalents. The same expansion bounds Dp(n−ba)/p(n) by C t exp(−c bta) for ba≤n/2. For ba>n/2 the nonnegative count is bounded by p(floor(n/2)) and the total is exponentially negligible. Riemann summation now gives height-two probability
```
∫_0^∞ (e^(−2x)−e^(−3x)) dx = 1/6.
```
The other heights are one with probability tending to 5/6 and zero with probability tending to zero. Height zero means distinct parts. The number of those is exponentially smaller than p(n): for u>0, its coefficient is at most exp(nu+Σ_(j≥1) log(1+e^(−uj))) ≤ exp(nu+π²/(12u)), by monotone integral comparison. Choose u=π/√(12n).

**What survives the height-two conditioning.** The first merger arity tA converges to density 6(e^(−2x)−e^(−3x)) on x≥0. Equivalently exp(−tA) tends to Beta(2,2), or tA tends to the sum of independent Exp(2) and Exp(3). Any fixed residue class of A becomes uniform and independent of the scaled arity, by the same Riemann sum on a sublattice. In particular the exact first pass is even half the time under height two in the limit, despite the next merger always being binary.

Archive connections: the [guarded Zeckendorf compiler](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) treats the carry as a detail one can retain; [square/cube cover tails](https://github.com/eliottcassidy2000/math/blob/eb5689cf389b580b201dd34e585e7d856b91019f/research/erdos367-935-simultaneous-square-cubic-moving-tail.md) give a separate occurrence of a sum of exponential scales; [tournament swap involutions](https://github.com/eliottcassidy2000/math/blob/58028fa23f45ca4dd4f98784760129c63246e469/01-canon/theorems/THM-014-swap-involution.md) also make the paired and parked objects play distinct roles. None identifies partition marks with tournaments or supplies a Collatz inference.

## Finite-size correction and the first merger's parity bias

The leading 1/6 law and arity limit were independently obtained in [Riemann's note](https://github.com/eliottcassidy2000/math/blob/7cb8afa22fd101c40ab5e9869bd9e860d94a953a/research/riemann-marked-automorphism-tower-random-partition-height.md). A sharper expansion gives
```
P(height 2) = 1/6 − t/12 + (1/12 − 19π²/108)/n + O(n^(−3/2)).
P(A even | height 2) − P(A odd | height 2)
  = 3π²/(4n) + O(n^(−3/2)).
```
To see the second formula, sign the exact a-summand by (−1)^a. Its rational multiplier of P(q) becomes
```
g_par(q)=(1−q)[q^4/(1+q²) − q^6/(1+q³)]
        = (3/4)(1−q)²+O((1−q)³).
```
Thus even arities have a genuine positive bias, but no term at the larger 1/√n scale. For the unsigned height-two multiplier g, Taylor expansion at 1 gives
```
g(q)=1/6 − (1/12)(1−q) − (79/72)(1−q)² + O((1−q)³).
```
The first Rademacher term gives Dp(n)/p(n)=t−1/n−t²/2+O(n^(−3/2)) and D²p(n)/p(n)=t²+O(n^(−3/2)). To justify using Taylor terms inside the coefficient extraction, subtract the cubic Taylor polynomial of either rational multiplier and write the remainder as (1−q)^4 H(q). H is rational with only simple poles at roots of unity other than 1, hence bounded Taylor coefficients. Its convolution with D⁴p is O(p(n)n^(−3/2)): for j≥n/2 use |D⁴p(j)| ≤ C p(j)j^(−2) from the smooth first term and the exponential remainder, then sum p(n−l)/p(n) ≤ C exp(−cl/√n). The lower half of the convolution is exponentially negligible, also by the first-term estimate. The cubic term itself has order O(p(n)n^(−3/2)). This proves the two corrections, including the signed coefficient after division by the unsigned probability.
