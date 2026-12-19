# Powerful-window finite-box law: total variation X^(−1/3+ε)

For any fixed list of distinct nonnegative integer offsets, the joint distribution of their exact square-powerful parts B₂(n+a_i), with n uniform in [X,2X], differs from its joint Haar CRT law by **O_(offsets,ε)(X^(−1/3+ε)) in total variation**. The same holds jointly with n modulo any fixed integer. This improves the exponent −1/4 in the [powerful-divisor inversion note](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-powerful-block-local-law-power-range.md). The change is in the stopping rule: split the largest square divisor into prime factors (with multiplicity), not the powerful block into whole sites.

Consequences:

* The [single-window density polynomial](https://github.com/eliottcassidy2000/math/blob/614118d82084b5f832c8960672f98063c6993d6b/research/hardy-erdos367-935-powerful-tail-full-log-polynomial.md) transfers to actual dyadic samples with an additional O(X^(−1/3+ε)) error, including for the whole-product definition after keeping its fixed small-prime residue. Its leading term is uniform for T→∞ with T≤X^(2/3−δ), for any fixed δ>0.
* The [square/cube joint law](https://github.com/eliottcassidy2000/math/blob/eb5689cf389b580b201dd34e585e7d856b91019f/research/erdos367-935-simultaneous-square-cubic-moving-tail.md) at thresholds T=X^τ and U=T^λ, 0<λ<1, transfers whenever τ<2/(3+λ). No extra work is required to read cubes: deleting the exact exponent-two primes from B₂ recovers B₃.
* Because the theorem retains the full vector on arbitrary distinct offsets, it also applies to the [overlapping-window joint law](https://github.com/eliottcassidy2000/math/blob/dc3daf0acda6479ee4d8f9d33660e29592c17afe/research/littlewood-erdos367-935-overlapping-powerful-window-joint-tail.md). A leading T^(−1/2) times logarithms transfers to T≤X^(2/3−δ); disjoint windows with leading T^(−1) transfer to T≤X^(1/3−δ).

None of these ranges bounds the largest individual window or settles either Erdős problem.

## The prime-by-prime first crossing

Write q(m)=∏ p^floor(v_p(m)/2), so q(m)^2 is the largest square divisor of m, and let Z=X^(1/3). First discard starts where some prime p>Z divides q(n+a_i). These start counts are at most

    O_k(Σ_(Z<p≤sqrt(2X+max a_i)) [X/p²+1]) = O_k(X/Z+sqrt X).

Now suppose ∏_i q(n+a_i)>Z, but every prime factor of these roots is ≤Z. List the prime factors individually, repeated to their exact multiplicity and keeping which offset supplies each. Take the first partial product b=∏_i d_i>Z. Then Z<b≤Z² and each d_i² divides n+a_i. The marked congruences, if compatible, specify one residue class modulo L=lcm(d_i²). For each i≠j their gcd divides |a_i−a_j|; hence L≥b²/C for a constant depending only on the offsets (multiply the pairwise gcd bounds). Summing the count X/L+O(1) over tuples with product in (Z,Z²] gives

    O_(offsets,ε)(X Z^(−1+ε) + Z^(2+ε)).

Here the number of ordered tuples with a fixed product b is d_k(b)≪_(k,ε)b^ε. Both main costs balance at X^(2/3+ε). Thus in the finite sample the exceptional event ∏ q>Z has probability O(X^(−1/3+ε)). This is the only step requiring the first-crossing stop.

## Uniformity for arbitrary bounded tests

As in the previous inversion, the exponent chain of a powerful divisor at one prime is 0,2,3,4,… . Its Möbius inverse uses at most two immediate levels, so any bounded test |f|≤1 of the whole powerful vector has an expansion over marked powerful divisors e_i | n+a_i, with absolute coefficient bounded by ∏ 2^ω(e_i). Work separately in each class of the fixed auxiliary modulus, if any. Keep only tuples with ∏ q(e_i)≤Z.

For a fixed root b, a powerful e with q(e)=b has at most 2^ω(b) lifts: every active exponent is either 2v_p(b) or 2v_p(b)+1. The weighted number of tuples with root product B is therefore O_(k,ε)(B^ε). Each retained congruence tuple has empirical-versus-Haar error O(1/X), including after imposing a fixed auxiliary class. The aggregate error is O(Z^(1+ε)/X). In Haar measure, the omitted absolute expansion is O(Z^(−1+ε)): for root product B the compatible modulus is at least B²/C, since it is divisible by lcm(q(e_i)^2). This also justifies interchanging the infinite inversion and expectation.

In the finite sample, an omitted tuple is possible only on the exceptional event bounded above. At any individual start the sum of absolute coefficients is O_(k,ε)(X^ε), by the fixed-order divisor bound applied to each n+a_i. Consequently the omitted finite-sample contribution is O(X^(−1/3+ε)), after adjusting ε. This proves uniformity over all bounded tests, and hence total variation.

The sidewise/whole-product conversion uses only primes dividing a nonzero difference of offsets. At such a prime it suffices to retain which sites are divisible by p alongside their B₂ data, so a fixed auxiliary modulus indeed carries the seam. All other primes occur at no more than one marked site.

Three archive connections: [the marked CRT stopping argument](https://github.com/eliottcassidy2000/math/blob/ca3de57b28306451b13275a1eb9270a1fa5edc54/research/erdos-367-935-unconditional-exception-set-three-quarters.md) supplies the threshold crossing, [the old first-hit Collatz ledger](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests preserving which factor caused the crossing, and [the Rule 150 joint replay](https://github.com/eliottcassidy2000/abstract-structures/blob/14e427d9cf842fb598baf9584f15da2234181d89/abstract-concepts/gauss-rule150-common-window-linear-replay-horizon.md) suggests carrying all site marks through one common address instead of comparing marginal windows.
