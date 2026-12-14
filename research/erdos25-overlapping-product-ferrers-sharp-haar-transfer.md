# Overlapping Ferrers profiles: a sharp joint Haar transfer for finitely many shifts

2026-12-14. The [product-Ferrers bracketing](https://github.com/eliottcassidy2000/abstract-structures/blob/5939174579bc5523ade7b0da72b2cb946f38ca59/abstract-concepts/erdos25-product-ferrers-profile-brackets.md) works even for infinite profile antichains, with independent prime banks. The earlier [two-shift valuation gluing](../05-knowledge/results/gauss_erdos25_ferrers_shifted_valuation_gluing_20261212.md) allows overlapping support for one right chain and gives a square-root loss. The following lifts the finite product theorem to **arbitrary overlapping prime supports**, and the loss is nearly linear rather than a fractional power. It is a restricted Erdős #25 theorem, not a resolution of the unrestricted problem.

Fix r distinct integer shifts a_0,…,a_(r−1). Let P be the joint valuation law (v_p(n−a_i))_(p,i) for a single Haar profinite integer. Let Q use independent Haar integers at the r shifts. For any measurable event E in the valuation arrays, with 0<δ=Q(E)≤1,
```
P(E) ≤ C_(a_0,…,a_(r−1)) δ [log log(e^e/δ)]^(r−1).
```
For r≥2 this amplification order is attained along a sequence of events of Q-mass tending to zero. It is a comparison on **valuations**; the full-coordinate diagonal law is singular.

## The multi-shift likelihood ratio

Call a prime good if it divides none of the pairwise differences, so the r shifts are distinct modulo p. Write m_v=(1−1/p)p^(-v) for the common marginal probability of valuation v. Under P at a good prime at most one valuation is positive. At the all-zero cell the likelihood ratio is
```
R_0=(1−r/p)/(1−1/p)^r ≤1.
```
At any cell with one positive valuation the ratio is exactly R_1=(1−1/p)^(-(r−1)); cells with more than one positive valuation have ratio zero. This includes p=r if it occurs as a good prime. At a bad prime put H=max_(i≠j) v_p(a_i−a_j). At most one coordinate can exceed H. If none does, only finitely many cells are possible. If one does, its marginal mass cancels in the ratio upper bound, while all other marginal factors are bounded below by a positive constant depending only on p,H,r. Thus every bad-prime ratio is bounded, and there are only finitely many such primes.

Valuation arrays are independent between primes in each law. For s≥2 the finite joint likelihood ratios R have
```
||R||_(L^s(Q)) ≤ C_a (log(s+2))^(r−1).
```
Indeed, bound the bad-prime factors by their suprema. At good primes p≤s bound R_p by R_1 and apply the [Mertens prime-product estimate](https://math.colgate.edu/~integers/graham17/graham17.pdf) to the product. At p>s, under Q the chance of at least one positive coordinate is ≤r/p, and R_1^s−1=O_r(s/p) because s/p≤1. Consequently E_Q R_p^s≤1+O_r(s/p²); the tail product contributes O_r(1) to its logarithm, even by summing over all integers above s. The finite likelihood ratios form a mean-one martingale under Q, bounded in L². Its limit gives the density of P by equality of cylinder integrals, with the same L^s bounds by Fatou. Hölder with s=max(2,log(1/δ)) proves the displayed comparison.

For sharpness let E_y require exactly one positive coordinate at each good p≤y. Its likelihood ratio is constant, equal to ∏_(p≤y,good)(1−1/p)^(-(r−1)), of order (log y)^(r−1). Under P the local probability is r/p, and under Q it is (r/p)(1−1/p)^(r−1). Thus log(1/Q(E_y)) is of order y by the prime estimates. This proves the claimed sharpness for general events, not for every bracketing error.

## Arithmetic consequence for overlapping product profiles

For each index u let A_u be a shifted-multiples union at a_0. For each fixed i≥1 let the family B_(i,u) be a nested chain, modulo marginal Haar-null sets, of shifted-multiples unions at a_i. The left family need not be ordered, and the several right-chain orders can differ arbitrarily. Use divisibility by **any primes** in each coordinate; common primes are allowed and need not be excised. Assume the diagonal unactivated union of the given physical rules is represented by
```
U = ⋃_u (A_u × B_(1,u) × … × B_(r−1,u))
```
in the joint valuation arrays. For example genuine compatible CRT rows can realize this representation, when their actual physical moduli and residues give the indicated union. No replacement of activation times is needed.

In the independent product Q, round one chain coordinate at a time by replacing every member in a mass bin of width 1/L by the union of that bin. For a fixed section in the other coordinates the old union has a highest occupied bin, and the new section has width larger by at most 1/L: all lower bins are contained in that highest rounded set, modulo one common null set. Integrate and sum over the r−1 coordinate replacements. Then merge left factors for each tuple of bins. This gives a **pointwise** upper cover with at most L^(r−1) rectangles, all factors still shifted-multiples unions, with Q excess at most (r−1)/L. The joint Haar excess is therefore
```
O_a((1+log log(L+2))^(r−1)/L).
```

To transfer to integers, apply the [Davenport–Erdős multiples theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf) to each of the finitely many rectangle factors. A fixed integer shift changes harmonic weights by a summable error. Finite-generator approximations converge from below with marginal upper logarithmic errors tending to zero; the sum of their errors controls the Boolean combination along the integers, without assuming independence there. Each finite approximation is periodic. Thus the rectangle union has logarithmic density equal to its **joint**, not independent, Haar value. It bounds the activated set from above. Finite collections of the original rules, after their finite activations, give periodic lower bounds approaching P(U). This proves logarithmic density equal to P(U), also after intersection with any fixed periodic chart. Arbitrary incomparable row profiles need not be bracketable this way, as the [marginal-rectangle obstruction](https://github.com/eliottcassidy2000/math/commit/bce5eca3e73e43a9ef12134e0dc2c163ff14988e) shows.

## Archive draws and scope

* The [two-anchor Ferrers order](https://github.com/eliottcassidy2000/math/blob/f9a567ac841bcbf0b6902a5b2c890d29a7436ab1/research/gauss_erdos25_two_anchor_ferrers_profile_chains_20261214.md) keeps the individual row comparisons; the present theorem pays only for the finite number of coordinate chains, not the width of the combined profile order.
* [Cubic prime-power collision laws](https://github.com/eliottcassidy2000/math/commit/6e841f7194ed667b44e1a62fd5c34f49f377dc7a) separate the ordinary local cells from the exceptional sheets. Here only primes dividing shift differences require a different likelihood estimate.
* [Finite Abel resolution](https://github.com/eliottcassidy2000/math/commit/73cec9da400b5babecfa53f5f9a6f403dfbf2fdd) illustrates a different quantitative error transfer; it does not show that these rectangle or likelihood conditions hold for a general arithmetic board.
