# Local rank escape and the size law of a prepared anchor

Three inputs are used, rather than treating them as competing claims: [the marked Pareto law](https://github.com/eliottcassidy2000/abstract-structures/blob/ded2fcaad761e60de94119ad0a034341b1cbd28c/abstract-concepts/gilbreath-prime-launch-least-factor-pareto-marks.md), [the exact product/bin-packing criterion](https://github.com/eliottcassidy2000/math/blob/1ae57fc84a1c2e00a1dc5a1908410f01503a0149/research/hardy_gilbreath_exact_late_corridor_anchor_packing_20261214.md), and [the asymptotic rank-to-physical transfer](https://github.com/eliottcassidy2000/math/blob/18311889f04de18cbbdb2791a8ae7ccec46c3814/research/fermat_gilbreath_prime_rank_factor_banks_rough_sieve_20261214.md).

## Conditional joint law

Fix an admissible mask A of m positive half-addresses, a fixed B≥max A, and H=H(X)→∞ with log H=o(log X). Condition prime launches P in (X,2X] on all targets being H-rough and next prime >P+2B. Denote their least factors by L_a. Optionally condition further on the endpoints p_(i−K−1),p_(i+K+1) lying within H of P, provided
```
  (K+1) log X · (log H)^m = o(H).
```
The latter restriction deletes o(1) of the rough genuine corridors by charging each actual gap at most 2(K+1) times. It therefore does not change any limit law, even if the endpoint event is not independent of factor sizes. But it ensures that no distinct odd label anywhere in the full neighboring rank block certifies a target.

For large H, distinct targets are coprime because any shared prime would divide a fixed nonzero half-difference. The smallest positive integer whose gcd with every target is nontrivial is
```
  M = product_(a in A) L_a.
```
It is an allowed single prior anchor exactly when M<P. The exponent log M/log H converges in distribution to S_m=Y_1+...+Y_m, with the Y_i independent and Pr(Y_i>t)=1/t for t≥1, by the existing joint law and continuity. In particular M=P^{o(1)} in probability (meaning Pr(M>P^ε)→0 for each ε>0). Thus almost every one of these local failures can nevertheless be certified by **one target-conditioned, possibly nonlocal anchor below P**. No knowledge of its factors before observing the targets is implied.

More generally allow several anchors, each less than H^c for fixed c>0 (thus also less than P eventually). The conditional distribution of the minimum number of anchors converges to the distribution of exact bin packing of the Y_i with capacity c, including +infinity when some item is too large. For any fixed bin count, witness feasibility is a union over finitely many partitions, with boundaries in the hyperplanes Σ_(i in I)Y_i=c. Those hyperplanes have zero measure because the joint law has a density. This justifies strict cap limits and makes no claim about a computational factoring shortcut.

For two targets the one-anchor probability is zero for c≤2 and otherwise equals
```
  F_2(c) = 1 − 2/c − 2 log(c−1)/c².
```
Indeed integrate (1−1/(c−y))y^-2 over y∈[1,c−1]. The at-most-two probability is (1−1/c)^2 for c>1 and zero otherwise. Hence the limiting difference between these two probabilities is the exact probability of needing two. For general fixed m, Pr(S_m>c)~m/c as c→∞: the single large item event gives the lower bound; if the maximum is ≤(1−ε)c and the sum exceeds c, two items are at least a positive constant times c, costing O_(m,ε)(c^-2). Then take ε→0. This tail statement takes the Pareto limit first; it is not a uniform polynomial-cutoff estimate.

## A separate uniform bound at the real launch cap

For large X, the conditional probability of needing more than one anchor below P is O_A((log H/log X)^2). To see this, every L_a is at most sqrt(P+O_A(1)). If at most one L_a exceeds X^η, where η is a sufficiently small fixed constant with η(m−1)<1/3, then M≪ X^{1/2+(m−1)η}<P. Failure consequently forces at least two specified forms to avoid prime factors through X^η, for at least one pair. On prime launches apply the upper-bound fundamental lemma to mixed cutoffs H at the other addresses and X^η at the two marked ones. As in the [asymptotic rank paper](https://github.com/eliottcassidy2000/math/blob/18311889f04de18cbbdb2791a8ae7ccec46c3814/research/fermat_gilbreath_prime_rank_factor_banks_rough_sieve_20261214.md), the weighted progression errors are negligible by Cauchy–Schwarz and Bombieri–Vinogradov; the level can be X^(1/3) with 1/(3η) fixed sufficiently large. For primes above H the two distinct, nonzero forbidden residues cost the Mertens product ≪(log H/log X)^2. [Fundamental lemma source](https://doi.org/10.1112/S0010437X24007632), Lemma 2.5. Divide the upper count (without a corridor or rank restriction) by the known asymptotic denominator with those restrictions. This argument does not give a matching lower bound.

For m≤2 there is in fact no failure at large P for a fixed-width corridor. For any distinct odd least factors p<q≤sqrt(P+2B), if q²≤P their product is strictly below P. If q²>P, use pq≤q(q−2)≤P+2B−2q<P for q>B. The same elementary argument proves all pairs are feasible for any odd-composite corridor of width at most 2sqrt(P), even if its address set grows. In a model that restricts each anchor to at most two eligible primes, this gives exact ceil(number of distinct eligible primes / 2) for full coverage of that set, without checking a matching. This pair feasibility does not eliminate the three-factor obstruction.

## Fixture and quantifiers

In the independent 128-neighbor fixture P=1,376,591, the two targets (P+2,P+6) have least factors 977 and 883, and every distinct odd label in the complete local block is coprime to the respective target. Yet one anchor M=977·883=862,691<P certifies both and is minimal. The largest anchor present in the local block is irrelevant. This result quantifies the distinction already visible in the [growing least-factor tape clone](https://github.com/eliottcassidy2000/math/blob/143d44b828a739b083d5a11193706294ff5db777/research/ramanujan_gilbreath_prime_corridor_least_factor_clone_growing_mask.md). It neither constructs a small fixed bank for many launches nor determines which marks the actual Gilbreath fold selects.
