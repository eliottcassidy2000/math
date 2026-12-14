# Unknown linear recurrences (and sparse outliers) in actual Gilbreath rows

The [exact height period estimate](https://github.com/eliottcassidy2000/math/blob/cd06dcc56fc123fee5df53c9ae64a8acae443ee5/research/weil_gilbreath_actual_fixed_depth_exact_height_periodic_run_sieve_20261214.md) and [output-bank sieve](https://github.com/eliottcassidy2000/math/blob/cba295573c2aff4eceff6819483dafa3c42966e4/research/gilbreath_actual_prime_fixed_depth_low_dimension_output_sieve.md) can see a recurrence even when its coefficients, factoring pattern and initial heights are entirely unknown. Rational coefficients of arbitrarily large height are allowed, and the recurrence can vary from start to start.

Fix positive depth d and recurrence order bound P. In a window of width H between X^epsilon and X near X, count adjacent k-entry depth-d height blocks, with full prime cones in the window, that satisfy some monic rational recurrence of order at most P. For fixed k>2P the count is
```
O_(d,k,P,epsilon)((H/log X)*(log X)^(-(k−2P)/(d+2P+1))).
```
In particular, runs following any one such recurrence have length O(H/log^A X) inside the window for every fixed A, by choosing k sufficiently large. No assumption is made about actual large prime gaps, dependence of the comparison signs, or the distribution of coefficients. This bounds **exact heights**, not recurrences or periods modulo a fixed small prime.

## Unknown coefficients do not cost unbounded coordinates

Let T denote forward shift on a finite word, with evaluation truncated to places where all terms exist. If words u,v satisfy monic recurrences f(T)u=0, g(T)v=0 of orders at most P, commutativity gives f(T)g(T)(u−v)=0 even on finite words: apply the second factor only over the domain where the first is defined. The product has order at most 2P. Its leading coefficient is one, so 2P initial values determine the difference. Thus two such words that agree in their first 2P entries agree everywhere, and the bank of words in [0,B]^k has cardinality at most (B+1)^(2P). One cannot uniformly replace those 2P prefix reads by 2P−1: put a single 1 in position P−1 of the initial P values (zero based) and use the respective recurrences u_(j+P)=0 and v_(j+P)=v_j. The words agree through position 2P−2 but disagree at 2P−1. This is sharpness of prefix identifiability, not a lower bound of the same exponent on bank cardinality.

Inserting the bank size in the cited output-bank estimate proves the bound. In more detail, the combination of a unit newest-gap pivot in each overlapping cone and the common-increment sieve yields H/B + H*B^(d+2P)/(log X)^(d+k+1). Taking B of order (log X)^((d+k+1)/(d+2P+1)) balances both terms. The inherited sieve constants depend on the fixed block length and depth.

## Sparse arbitrary outliers

Suppose the observed height word has at most e arbitrary wrong positions relative to some unknown rational recurrence of order at most P; the latent values at wrong positions need not be bounded or integral. For k≥2P(e+1)+e, its integer word bank still has at most O_(k,P,e)((B+1)^(2P+e)) words. Accordingly the exponent in the displayed prime bound becomes (k−2P−e)/(d+2P+e+1) whenever positive.

To prove the bank estimate, select the error set E and the exponent s of T dividing an annulling polynomial. After the first s entries the latent tail satisfies a recurrence of order at most P−s with nonzero constant term. There is a clean consecutive interval of at least 2(P−s) sites in that tail: delete ≤e sites and use the longest gap, since k−s−e≥2(P−s)(e+1). Choose such an interval deterministically from E,s. On it the latent reads are known and bounded. If two latent tails share those reads, their difference satisfies the product of two recurrences, of order ≤2(P−s), with both leading and constant coefficients nonzero. Propagate zeros both forward and backward to conclude that the latent tails coincide. If P−s=0 the latent tail is identically zero without observations. In addition to the clean window keep the observed first s entries and the observed errors in the rest of the tail. This uses at most 2(P−s)+s+e≤2P+e bounded coordinates; there are only finitely many choices of s and E. No bound on the incorrect latent entries was used.

This is a positive statement about what exact structure an actual-prime row can rarely contain. It does not bound patterns specified only by parity, divisibility, or an approximate recurrence with errors at every site.
