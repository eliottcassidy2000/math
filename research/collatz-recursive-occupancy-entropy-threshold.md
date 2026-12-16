# Recursive occupancy places the signed Collatz escape threshold above linear

For either signed shortcut map T_s and any set S of positive integers closed under T_s on which T_s is injective, write F(X)=#(S intersect [1,X]). This includes a nonrepeating forward orbit and an individual primitive cycle. Put alpha=log_3 2 and theta=H_2(alpha)=0.949955527... . Then, uniformly in S,
```
F(X) << X^theta / sqrt(log(2X)).
```
This sharpens the [one-pass occupancy bound](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) by feeding the endpoint count back into the same orbit rather than counting all small integers. The same upper bound holds in **every translated height interval**, uniformly in its location; see below. No optimality of theta is claimed.

## Proof

Take k=floor(log_2 X) for large X. Fix d=2. If a marked address has o<=alpha k-d odd symbols, its slope 3^o/2^k is at most 1/9. The additive carry has absolute size <=(3/2)^k, because each step amplifies prior perturbations by at most 3/2 and adds at most 1/2. Thus all low addresses land in [1,X/2] for sufficiently large X. They contribute at most F(X/2): closure puts their destinations in S and injectivity prevents any collisions.

Each high address o>alpha k-d occupies a unique residue mod 2^k and so has at most two representatives in [1,X]. The tail of binom(k,i) above this threshold is at most a fixed multiple of its first term, since the adjacent-term ratio is eventually bounded strictly below one. Stirling's inequalities bound that first term by O(2^(k theta)/sqrt(k)); moving the index alpha k by the bounded d only changes the multiplicative constant. Therefore
```
F(X) <= F(X/2) + C X^theta / sqrt(log(2X)).
```
Iterate at X/2^j, stopping at the universal small-X threshold. In the first half of the logarithmic range all denominators are comparable to sqrt(log(2X)) and the numerator ratios form a geometric series. The remainder is O(X^(theta/2) log X), smaller than the desired bound. This proves the claim by induction or direct summation.

## Translated intervals at the same exponent

Combine the same-orbit recursion with [Euler's separate odd-count pooling](https://github.com/eliottcassidy2000/math/blob/312a5856d354c3bd77788f5c2a62d84fe15d25cd/research/collatz-uniform-short-interval-occupancy-moving-mark.md). For an interval of length X, take k=floor(log_2 X) and now choose a sufficiently large fixed integer d. High words o>alpha k-d still cost C_d X^theta/sqrt(log(2X)), independently of location. For each exact low count o, the destinations lie in a single translated interval with length at most
```
X*3^o/2^k + 2(3/2)^k + 2.
```
The additive 2 absorbs rounding. Because T^k is injective on S, that cohort is bounded by the same uniform interval capacity function at this smaller length. Index the low cohorts by j=floor(alpha k-d)-o>=0. Then their lengths are at most X*3^(-d-j)+C X^gamma, gamma=log_2(3/2)<1.

Here is an explicit induction check. Choose gamma<eta<1 and set phi(X)=X^theta/sqrt(log(2X)), increasing for X>=2. The cohorts whose linear term X*3^(-d-j) is at most X^eta together cost at most O(log X) times the inductive bound at 2X^eta, which is o(phi(X)) times the induction constant. In the remaining cohorts the carry term is smaller than the linear term for large X, and the ratio of square-root logarithms is bounded by a constant depending only on eta. Consequently their contribution divided by phi(X) is bounded by the induction constant times
```
C_eta sum_(j>=0) (2*3^(-d-j))^theta.
```
Fix d making this less than 1/2, then take the universal large-X threshold so that smaller cohorts contribute less than 1/4 of the induction constant. The high words and all bounded X are absorbed by choosing that constant large enough. All queried smaller intervals have lengths strictly below X for large X, so induction (for integer lengths, rounding upward if necessary) closes. The extreme positions of the input interval never enter the constants.

## Consequences for the same marked orbit

For a nonrepeating orbit define its bare multiplier A_j=3^o_j/2^j. The [exact signed table product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) already gives 4x_j+s comparable to (4x_0+s)A_j. Therefore for a fixed seed:

- A_j exceeds j^b on a density-one set of times for every b<1/theta=1.052680858... (either sign). At b=1/theta, it still exceeds j^b (log j)^eta on a density-one set whenever eta<1/(2theta). Indeed the number of exceptions through N is bounded by F(C N^b (log N)^eta), which is o(N). This strengthens [Shannon's earlier logarithmic surplus frequency bound](https://github.com/eliottcassidy2000/math/blob/da8a79e86c792d9ae38a858b734e7b82d7d1980c/research/collatz-nonperiodic-plus-rail-logarithmic-surplus-frequency.md) and incorporates the signed table comparison.
- For every p>theta the series sum_j A_j^(-p) converges. At p=theta it converges after inserting (log(2+A_j))^(-q) for q>1/2. This follows by counting states in dyadic height intervals and summing their total reciprocal weight.
- On any primitive cycle entirely above Y the total absolute log correction is at most O(Y^(theta-1)/sqrt(log(2Y))), independently of the period. It bounds the discrepancy between the bare multiplier and a closed marked return, but does not exclude all cycles.

The narrow benefit is that smaller endpoints become part of the same capacity budget. It does not prove recurrence of a bounded multiplier, and leaves the genuinely escaping addresses open.

## Archive transfers

[The two transitions at 65](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7) motivate separating the number of possible local addresses from the number of distinct image heights. [The guarded Ferrers slice](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) motivates reusing the narrower budget only through an actual injective embedding. [The marked Tate boundary](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) supplies the scope warning: a bounded correction in a fixed frame is not a global upper height bound.
