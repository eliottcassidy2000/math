# Unrestricted large-modulus runs are rare in actual prime-difference rows

Put L=log X, and fix 0<theta<1 and eta>0 with theta+eta<1. Use half-gaps between consecutive odd primes as row zero and iterate adjacent absolute differences. Let k=floor(L^theta). Among starting primes P in [X,2X], the proportion for which **some** depth d and **some** modulus q satisfy all of
```
0 ≤ d log 2 ≤ (1−theta−eta) log L,
q ≥ 2^d L^(2 theta + 2 eta),
k consecutive depth-d cells beginning at P lie in one class mod q
```
is O_(theta,eta)(L^(−eta)). There is no assumption on the input gap heights or actual output heights. The modulus may be any integer ≥2, including an odd prime, and the residue, modulus and depth may all vary with the start. For example, at theta=1/4 this allows d≤(log L)/4 and any q≥L^(4/5), with exceptional proportion O(L^(−1/16)).

This is a large-modulus **frequency** estimate. It does not cover q=2 or any fixed odd prime, does not rule out isolated examples, and does not prove Gilbreath.

## Charge the missing height cap only once

Take G=L^(1+theta+eta) and let D be the largest allowed depth. To know any of the indicated k-wide rows uses just the first k+D raw half-gaps. For large X they all end before 3X, since the prime number theorem puts more than k+D primes in (2X,3X). Among consecutive-prime gaps with both endpoints in [X,3X], at most X/G have half-size greater than G: their disjoint physical lengths are >2G. Each such gap occurs in at most k+D candidate starts' input blocks. Thus all starts with even one such gap cost O((k+D)X/G). Divide by the prime count of [X,2X] to get O(L^(−eta)), the claimed rate. **This one discard applies to every depth and modulus together**, not once per unioned condition.

For every other start, every output height in every row is bounded by G: adjacent absolute differences of nonnegative entries never exceed the maximum of those entries. Therefore, for a particular q and class r the effective integer palette has size
```
|A| ≤ 1+G/q ≤ 1+L^(1−theta−eta)/2^d,
2^d |A| ≤ 2 L^(1−theta−eta).
```
It lies in the [growing-depth finite-palette prime bound](https://github.com/eliottcassidy2000/math/blob/0e8eca7687b45992f4200a7897aadb58fd57544c/research/weil_gilbreath_uniform_growing_depth_finite_palette_prime_runs_20261214.md) with fixed margin at least eta/2 for large X. In the exceptional-set bound there, k log L/(d+1) is bounded below by a positive multiple of k throughout the present depth range. Thus each fixed palette allows O(X exp(−c_(theta,eta) k)) raw starts, uniformly.

Even though q is unbounded, on [0,G] there are only polynomially many different palettes to union: q≤G yields at most O(G²) choices of q and r, and when q>G any nonempty such palette is a singleton. The number of depths is O(log L). Sum only the short-height exponential bound over these choices, obtaining o(X L^(−1−eta)); the large-gap term was already charged before the union. This proves the assertion.

The exact choice of input-window charge is the same structural idea as [the periodic drift interval charge](https://github.com/eliottcassidy2000/math/blob/c7b05f3e67a5afa4101e1c8aa8d6723cc54ea5b6/research/gilbreath_periodic_cold_drift_primorial_bound_20261214.md), but no periodicity is used. [Sparse exceptional first-row changes](https://github.com/eliottcassidy2000/abstract-structures/blob/61e1a588bcd0a5745b75f013f0388375401a53f0/abstract-concepts/gilbreath-prime-cold-sieve-sparse-exceptional-gap-changes.md) instead keep free gap parameters after some positions; here the charge is for every input gap behind a deeper row. [Primorial shift plateaux](https://github.com/eliottcassidy2000/math/blob/43dde6b66bab808871eca52d4bdc205fe5dc38c1/research/weil_gilbreath_prime_collar_integer_stride_variation_20261214.md) concern equality of actual shifted integer labels and are not used to replace residue runs by exact integer plateaux.
