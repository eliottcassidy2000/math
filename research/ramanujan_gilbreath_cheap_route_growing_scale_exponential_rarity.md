# Cheap prime routes are exponentially rare on the log-log square scale

Sharpen [Kaczynski's all-direction shallow toll](https://github.com/eliottcassidy2000/math/blob/be500b0b73e15d3ad5111e205f4cb0c510ee4be7/research/gilbreath_typical_origin_all_direction_shallow_toll_20261214.md). Instead of keeping only the low half of the siblings, retain the entire integer toll word and charge each inverse fold at its actual depth, not the final depth. No independent prime-gap or direction model is introduced.

Write L=log X, ℓ=log L. Take fixed β≥0 and κ>0 with
```
Γ = κ(1−β) − (log 2) κ²/2 > 0.
```
Put d=floor(κℓ) and T=floor(d L^β). Among gaps immediately following primes in [X,2X], the number of origins admitting **any** forward route of d steps whose total actual skipped-sibling toll is at most T is
```
≤ X exp(−(Γ/2) ℓ² + O(ℓ log ℓ)).
```
There is no cap on gaps in this statement. In particular the condition on depth is β+κ log 2/2<1 rather than β+κ log 2<1. The estimate is on origins at a moving bulk scale, not on the leading wall or proven merely on a fixed finite set of prime gaps.

## Invert a whole integer toll word, including every turn

The origin is a singleton gap g. Fix the d choices of left or right expansion and the d skipped-sibling heights s_j≥0. At step j the skipped sibling is the apex of j gaps, and only the new extreme gap y is unknown. As a function of y this is a composition of j−1 folds with all centers known from the old interval. This holds on either side by reflection. Each fold has at most two integer preimages, so the entire route has at most
```
prod_(1≤j≤d) 2^(j−1) = 2^(d(d−1)/2)
```
reconstructions for fixed g and data. Inverting also gives y≤s_j plus the sum of those j−1 centers, all bounded by the previous maximum gap (an absolute difference never exceeds its larger parent). If g≤G and sum s_j≤T, every resulting top gap is at most d!(G+dT) by elementary induction. This bound on span is used only for the sieve, not to add more possible gap choices.

The number of nonnegative toll words with sum≤T is binom(T+d,d). Thus with g≤G the logarithm of the count of named shapes is at most
```
log G + d log 2 + log binom(T+d,d) + (log 2)d(d−1)/2
≤ log G + (βκ+(log 2)κ²/2)ℓ² + O(ℓ).
```
Naming a route may count one shape more than once; it can only increase this upper bound. The direction word identifies its original gap's offset within the packet.

## One prime tuple per reconstructed shape

Choose G=floor(exp(Γℓ²/2)). Starting gaps larger than G already occur at most O(X/G) times, since the following prime gaps telescope across [X,2X] (the final successor is O(X) by Bertrand). For every counted shape the packet starts inside [X/2,3X] for large X and its d+2 distinct prime offsets have absolute spread at most 2(d+1)d!(G+dT), with logarithm O(ℓ²).

Use the [Montgomery–Vaughan arithmetic large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) as in the [early-flat-packet estimate](ramanujan_gilbreath_long_early_flat_prime_packets_large_sieve.md). With s=d+2, retain primes ℓ^6<p≤X^(1/(32s)), and truncate the squarefree weight sum at sqrt(X). The normalized product weight has expected log d' at most L/16 for its weight index d', so truncation keeps at least half. Collisions of offsets cost at most O(s² ℓ²/(ℓ^6 log ℓ)) in the sum of occupied residues divided by p. Consequently the log sieve denominator is at least
```
s(ℓ−O(log ℓ)) = κℓ²−O(ℓ log ℓ)
```
uniformly over the shapes. All tested prime values exceed the retained sieve primes. Use this bound after dropping the extra condition that the d+2 primes are consecutive. Multiply by the number of named shapes and add the O(X/G) count. The choice of G balances both error branches, giving the theorem.

For example κ=(1−β)/log 2 gives the largest stated exponent (1−β)^2/(4 log 2). This proves that, apart from a superpolylogarithmically small exception set, origins of size at most T+1 die as possible hot sources by depth d, in **all** directions. It still does not show most actual origins have height at most T, or rule out a wall that systematically selects rare or larger origins. Compare the [parity encoder](https://github.com/eliottcassidy2000/abstract-structures/blob/3a41075f89f59961075d9dab0c16797de1778431/cards/marked-ray-escape/gilbreath-path-triangular-sibling-code.md), which is bijective on bits; here integer ambiguity is real, but its exact depth price is what permits the improvement.
