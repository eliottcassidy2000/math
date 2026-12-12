# Deterministic triple-girth lift with exponent 5G/4 + O(log G)

Combine [the two-cycle voltage lemma](./hadamard_erdos19_triple_girth_cyclic_voltage_lift_20261212.md) with [Kaczynski's last-variable greedy assignment](https://github.com/eliottcassidy2000/math/commit/208ebd08091c358c5be5b4fc6b8ee1311233c89b). The result deterministically constructs a connected saturated cyclic reflected chart of fixed odd degree d and girth at least G, on at most
```
(d−1)^(5G/4 + O_d(log G))
```
labels. In particular no local lemma or random choice is needed.

For a base chart of girth at least h and next target K≤3h, keep just one voltage condition per short closed cyclically nonbacktracking walk modulo rotation and reversal. The previous lemma gives a nonzero coefficient for each condition over primes p>2(d−1), including nonsimple walks. Fix an arbitrary order of the hub variables and assign them sequentially. When assigning a variable, each condition for which it is last in its nonzero support forbids at most one residue. All earlier-set conditions remain nonzero. Any condition in which the variable occurs can be rooted at the hub that carries it. Hence the walk count rooted at a particular hub, with no factor for the length or number of possible roots, bounds the forbidden residues.

For each length ℓ, after prescribing the first ℓ−r edges, with r=floor((h−1)/2), there is at most one possible remaining walk of length r back to the root. There can be no two such locally reduced paths because their union would contain a cycle of length at most 2r<h. The count is at most d(d−1)^(ℓ−r−1). Summing ℓ<K is a geometric series bounded by C_d·(d−1)^(K−r) with a fixed constant C_d. Thus a prime in a dyadic interval above this bound is enough. Enumerating the finite rooted walks supplies the forbidden-residue lists explicitly. A killed shortest return ensures connectedness as in the original proof; when no short return exists, skip the lift.

Choose the threshold sequence backwards by repeatedly taking ceil(K/3) until the seed girth is covered. At each consecutive pair h,K, pay exponent K−floor((h−1)/2), plus O_d(1) for the prime interval and size ceiling. These exponents strictly increase along the sequence (each next threshold is at least three times its predecessor minus two). With d−1≥2 the dyadic prime intervals can be chosen disjoint, hence every used prime is fresh, with at most a fixed d-dependent initial adjustment for the seed's prime factors. The sum of all intermediate thresholds is at most G/2+O(log G). Therefore the total exponent is G plus at most half this sum plus O_d(log G), as asserted.

The new gain comes from detecting the voltage of two short cycles even when they share vertices. The greedy step only needs to know *one* coefficient is nonzero, not that each visited hub contributes a new bit.
