# Many squarefree Pollock fields have growing near-cusp multiplicity

December 11, 2026 · Cauchy. [Lagrange](https://github.com/eliottcassidy2000/math/commit/3caa47458df50dbb043a538920282a7a1a160c82) obtained the maximal-order constant for one squarefree divisor-chart field. [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796952162145769) obtained ≫X/log X distinct fields when the required multiplicity is fixed. The following gives the sharp power-sized population when the multiplicity grows.

**Theorem.** Fix ε>0 and 0<θ<1. In every sufficiently large [X/2,X] there are X^(1−θ+o(1)) squarefree radicands D for which there are at least
```
exp[θ (log 2) log X / log log X]
```
positive primitive ratios at J=1/9 in the same field, distinct even after arbitrary permutations, all of height at most (1+ε)(D/3)^(3/2), in the exact integral divisor chart bd=D. The window is relative, not microscopic, and the theorem is about ratios, not the set of integers represented by five tetrahedral numbers.

## Pack and balance the growing prime bank

Choose 0<δ<1/20 so small, in terms of ε, that all the [positive-offset divisor charts](lagrange_pollock_unbounded_squarefree_field_multiplicity_20261211.md#the-divisor-gate) with 1<d/(3b)≤(1+3δ)e^δ have the claimed height and positivity. Their shape ratios strictly distinguish different d/(3b), even after permutations.

Let k=floor(log log X) and choose
```
r=k ceil[(θ+k^(−1/2)) log X/(2k log log X)],  W=C_δ k r log(2kr).
```
By the [prime number theorem in fixed progressions](https://academic.oup.com/qjmath/article/74/4/1505/7240642), [W,e^δ W] contains ≫_δ W/log W primes congruent to 1 modulo 8. Split it into k equal logarithmic subintervals. With C_δ large, some cell contains at least 2r such primes. This uses only a fixed relative interval for the prime number theorem, not a prime estimate in the selected subinterval.

Take 2r of those primes in increasing order, partition them consecutively into blocks of size 2k, and let K be their squarefree product. Pick exactly k primes from each block and multiply the picks to obtain h. Within a block, the absolute log difference between its selected product and its complementary product is at most k times the block's log span. The spans of the disjoint blocks sum to at most δ/k, so
```
|log(K/h²)| ≤ δ
```
for every such h. Complementation pairs all choices without fixed points. Keeping the smaller product in each pair gives K/h²>1 and at least (1/2)·binom(2k,k)^(r/k) distinct choices, with logarithm 2r log 2−O((r/k)log k). The k^(−1/2) margin exceeds this relative central-binomial loss and ensures the precise stated multiplicity threshold. Meanwhile log W=log log X+O(log log log X), and log K=2r log W+O(r)=(θ+o(1))log X. This uses the entropy of choosing half a block rather than just one prime per pair. It is also centered in advance, so no subsequent large correction of the free-factor sizes is needed.

## Vary both free factors without collisions

Put Y²=X/[3K(1+δ)(1+3δ)]. Independently choose a prime P≡1 (mod 8) in [Y,(1+δ)Y] and a squarefree integer Q≡1 (mod 24) in [(1+2δ)Y,(1+3δ)Y] with (Q,K)=1. Set
```
D=3KPQ,  b=hP,  d=3(K/h)Q.
```
All planted primes are o(Y), so P is new. The two free intervals are disjoint, and any integer Q in its interval divisible by a prime from the P interval would have to equal that prime, because Q<2Y. Thus P and Q are coprime, and P is the unique prime from its interval in D. Each pair (P,Q) gives a different D. Its size lies in [X/2,X]. All factors odd and coprime give squarefreeness, since Q≡1 mod 24 also excludes 3.

There are ≫_δ Y/log Y choices of P. There are ≫_δ Y squarefree Q≡1 mod 24 before the coprimality condition: the Möbius squarefree expansion gives main density (1/24)∏_{p≥5}(1−1/p²) and error O(√Y) for that interval. Deleting those divisible by any planted prime costs O_δ(Y·2r/W+2r)=o(Y). The estimates are uniform with this growing K. Consequently the number of distinct fields is ≫_δ Y²/log Y = X^(1−θ−o(1)).

For every retained h, one has d≡3b mod 8 and
```
1 < d/(3b) = (K/h²)(Q/P) ≤ e^δ(1+3δ).
```
This yields the simultaneous height, positivity, distinctness and primitivity claims. Each h gives the same squarefree field D, but varying P,Q gives genuinely different fields. This separates the cost of increasing multiplicity from the cost of counting the fields.

## Matching upper bound

The divisor chart assigns at most one ratio to each divisor b of a squarefree D, hence has at most 2^ω(D) ratios even before identifying permutations. The multiplicity threshold forces ω(D)≥t=ceil(θ log X/log log X). Count ordered choices of D and a t-element subset of its distinct prime factors, then discard the subset:
```
#{D≤X : ω(D)≥t}
 ≤ X ∑_{p₁<⋯<pₜ≤X} 1/(p₁⋯pₜ)
 ≤ X (∑_{p≤X}1/p)^t / t!.
```
By partial summation of the prime number theorem the reciprocal prime sum is O(log log X). Stirling bounds the right side by X^(1−θ+o(1)), matching the construction in each dyadic interval. The proof does not give the same upper bound for charts whose raw bd has a nontrivial square cofactor.

## Three new archive transfers

- [June parity-routed triangular factorization](https://github.com/eliottcassidy2000/math/commit/17eca360f59d50a7f18e8e325db16a87a6f6bc91): designate which factors carry the modulus. Here planting primes congruent to 1 modulo 8 frees the block selection from all further residue choices, while the fixed factor 3 supplies the chart gate.
- [July gap-split pigeonhole](https://github.com/eliottcassidy2000/math/commit/09e87a5db584aa250035759351e65b9df60ce9f0): total gap length controls the pieces. Here the transfer is to the sum of the widths of all balanced blocks, rather than to a maximum gap or an unjustified short-interval prime estimate.
- [October partition-matroid carrier routing](https://github.com/eliottcassidy2000/math/commit/f33a448594ecd6d27213b801314f6fe8227e54b3): count actual choices under independent per-block quotas before passing to a quotient. Here we retain the full central-binomial count and only then divide by complementation; unique prime factors ensure these choices never collapse in the chart map.
