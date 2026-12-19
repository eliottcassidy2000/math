# Almost every prime needs a dense mark word in the reversed-star family

The [exact reversed-star p,7p pairs](https://github.com/eliottcassidy2000/math/blob/0efb5698ebadbceed4c0175d75e8c31751abd794/research/littlewood-chan-pak-exact-reversed-star-prime-sevenfold-pairs.md) are genuinely constructive, but the same family cannot usually reach large primes with few backward arcs. For any fixed 0<θ<1/2, the number of prime targets p≤X having a reversed-star representation with at most θ log₂ p marked arcs is

    O_θ(X^(H₂(θ)+o(1))),

where H₂ is binary entropy. Thus outside a density-zero set of primes, **every** such representation, if one exists, needs at least (1/2−o(1)) log₂ p marked arcs. The same lower bound holds for unmarked bits in the normalized span. This is specific to the common-tail family; it does not replace [Gauss's general sparse-reversal bound](https://github.com/eliottcassidy2000/math/blob/6f532e62ca4abca884e42a820a9ec90183d4cce0/research/gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md).

## Compress before counting

Trim leading zeros and trailing ones from the reversal word. The count is unchanged and the number of marks cannot increase. For a nontrivial target h the remaining word starts in 1, ends in 0 and has length n≤⌊log₂(h−1)⌋+2, since the two endpoints contribute 2^(n−2) to its path count. Given h≤X, put L=⌊log₂(X−1)⌋+2. Pad the normalized word **on the left with zeros** to length L. This is an injection: the first 1 identifies where the unpadded word starts. It preserves the number of marks. Consequently the total number of targets, prime or otherwise, with a normalized representation using at most r marks is bounded by Σ_(i≤r) binom(L,i). For r=θ log₂ X this proves the entropy estimate. Since π(X) has order X/log X and H₂(θ)<1, the exceptional primes have density zero. The constant 1/2 refers to a one-sided lower bound on the smaller symbol count, not a claim that most primes are representable.

Reverse-complementing the normalized word interchanges marks and unmarked positions and preserves the full count: each weighted 10 pair maps to a weighted 10 pair of the same distance, and the normalized number of 1-runs equals its number of 0-runs. Thus both symbols obey the same lower bound for every representation of almost every prime.

The same injection gives a finite moderate-deviation bound. For all counts ≤X, the number that admit a normalized word with fewer than L/2−t marks, or fewer than that many zeros, is at most

    2^(L+1) exp(−2t²/L).

For primes in [X,2X] take L=⌊log₂(2X−1)⌋+2 and t=c√(L log L) with c>1/√2. The bound is o(X/log X), so for all but o(X/log X) primes in that interval every word uses at least L/2−c√(L log L) bits of each kind. Replacing X by 7X and using the same all-target bound shows that the exact sevenfold partners of almost all primes, whenever represented in this family, must also have dense marks. This uses no primality assumption on 7p and does not assert a distribution of primes among the realized counts.
