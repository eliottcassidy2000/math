# Sparse near-threshold primes are the only remaining joint hub obstruction

For the fixed cap-291 hub, let B_m be all individually permissive additional primes at m complete returns. Each such prime is tested on the same physical word, with its own possible starting phase. The [large-prime hub clock](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) supplies an unconditional asymptotic decomposition, beyond the finite depth censuses:

1. **Keep the whole depth-m bank, shorten the word by O(m/log m).** For all large m, with k=m−O(m/log m), there is a product subcube of at least 108^(k−O(m/log m)) physical k-tuples that passes **every prime in B_m**.
2. **Keep all m slots, drop only O(m/log² m) near-critical primes.** There is a specified exceptional subset E_m of that size such that B_m minus E_m admits a product subcube of at least 108^(m−O(m/log m)) physical m-tuples. Any fixed partial assignment occupying at most O(m/log m) additional slots can be respected by increasing the slack constant.

These are word-admissibility results with separately retained prime phases; any finite set of those phases glues by CRT. They do not show that the exceptional primes can be reinserted. The depth-m bank being tested on a shorter word is **not** the reselected bank for that shorter depth.

## Turn a short interval of admissible phases into a sparse assignment

Scale the physical offsets by 6, so one return advances by M=10010 and all divided offsets lie in [0,M]. Among the 221 offsets, 144 are mandatory and 77 are optional. For every prime p>M, two distinct offsets from a single return span cannot coincide mod p. Once its start avoids the mandatory set, that return has either no restriction or exactly one physical optional endpoint to avoid. In the latter case at least one of the 108 words avoids it, by definition of optional. Across k returns the total interval is [0,kM]. At most 1+floor(kM/p) potential endpoint positions are congruent to a given forbidden class in that interval. A boundary belongs to two returns, but boundary offsets are mandatory and are already avoided, so each optional hit charges just one slot.

Let L_p be the largest number of complete returns individually permitted at p. The exact clockwise gaps from the mandatory-offset formula give, uniformly over p>M,
```
L_p = (D(p^(-1) mod M)/M)·p + O(1),
209 ≤ D ≤ 932.
```
For fixed p≤M not dividing the period, closure of the hub phases bounds L_p≤p−1; the primes dividing the period are already all in the base wheel. Thus for all sufficiently large m, every p in B_m satisfies p>M and p≥(M/932−o(1))m. In particular use the loose bound p≥10m. If k≤m, one such prime can constrain at most 1+floor(kM/p)≤1002 slots; use C₀=1002.

A clean segment of length L_p≥k supplies L_p−k+1 distinct admissible starting phases for its length-k windows (the phase advance M is invertible mod p and L_p<p). If a particular slot j must remain unmodified, at most 77 of those phase candidates are bad for this purpose: one for each optional offset at that slot. Thus for a set U of already claimed slots, at most 77|U| phase candidates would constrain one of them. If L_p−k+1>77|U|, choose a phase outside that union. Assign one compatible word at each newly constrained slot, and leave all other slots free. Inductively all prime guards stay satisfied, while at most C₀ additional slots are claimed per prime. This is a literal disjoint support argument, not sieve independence.

## A common slack budget

Primes p>180k+1 are automatic for **every** k-tuple by its physical endpoint count and can be ignored. The number n_m of primes considered is therefore O(m/log m), uniformly for k≤m. Fix a large absolute A with
```
Δ = ceil(A m/log m) > 77 C₀ · π(180m+1) + 1
```
for all sufficiently large m (or add 77 times the number of externally pinned slots). For the first conclusion take k=m−Δ and apply the disjoint-support argument to every p in B_m, since L_p−k+1≥Δ+1. All forced assignments use at most C₀n_m=O(m/log m) slots and the unconstrained slots can be chosen independently in 108 ways.

For the second conclusion take k=m and define
```
E_m = { p∈B_m : p≤180m+1 and m≤L_p<m+Δ }.
```
The same greedy argument applies to every remaining prime. To count E_m, fix an invertible p-class modulo M. Its D is fixed, and the uniform O(1) error in the exact return-gap formula localizes p to an interval of length O(Δ) around M m/D. By the classical Brun–Titchmarsh bound in intervals for the fixed modulus M, each such interval contains O(Δ/log Δ) primes in the prescribed reduced class (the interval length tends to infinity and M is fixed). There are just φ(M)=2880 classes. Therefore |E_m|=O(m/log² m), as claimed. This asymptotic upper bound does not require any independence of primality across slots.

## Transfer and boundary

This uses the [guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) idea of keeping a physical separator, except the separators here are *chosen* by shifting phases. The [congruence ownership certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/congruence-single-owner-implication-certificate.md) motivates paying one owner per constrained slot rather than demanding every prime phase work on every coordinate. The [directional reentry seam](https://github.com/eliottcassidy2000/math/blob/62ba775881561d1f4088c7d4a205702049530727/research/gilbreath-hub-eight-reentry-old-guard-window-signatures.md) shows why E_m is a real missing step: a single nearly rigid guard can force a conflict at a specified physical digit. Finally, the [minimum-bank diagram](https://github.com/eliottcassidy2000/math/blob/5ba221c4bb3b8310c4b0508476c79d98aa8f633c/research/gilbreath-hub-minimum-prime-banks-depth4-7-decision-diagram.md) gives a concrete finite compiler for leftover overlapping demands, not a proof that the exceptional demands are compatible.

No positive prime-start conclusion follows: all starts chosen here are separate residue phases of a marked word, and the base hub still lies inside a particular finite-wheel chart.

## Sorting by slack gives density one and a bounded core

The previous estimate with Δ proportional to m/log m counts all primes before assigning any of them. Ordering them by their slack removes that loss. Among relevant individually permissive primes p≤180m+1, define s_p=L_p−m. Uniformly in m and s≥0, the same fixed-class interval localization and Brun–Titchmarsh estimate give
```
N_m(s) = #{p≤180m+1 : 0≤s_p≤s}
       ≪ (s+1)/log(s+2).
```
For bounded s enlarge the absolute constant; the positive integer interval in each of the 2880 classes contains O(s+1) integers before any sieve. For unbounded s, each admissible p-class occupies an interval of length O(s+1), with length constants independent of m. The count remains uniform. Work at m large enough that every relevant permissive prime is >M and ≥10m, as above.

Choose a **fixed** integer s₀ so large that for every s≥s₀,
```
77 C₀ N_m(s) < s+1
```
uniformly in m. This is possible because the logarithm grows; no good numerical s₀ is claimed. Let K_m be the sub-bank with s_p<s₀. It contains O(1) primes with an absolute bound. Then:

> The full depth-m bank has a physical word **if and only if** the bounded critical bank K_m has one, for all sufficiently large m.

Necessity is immediate. To prove sufficiency take a witness for K_m and fix one of its admissible phases for each core prime. Retain its choices only at slots actually hit by an optional endpoint under at least one such phase; all other slots are still unconstrained. This reserves at most C₀|K_m| slots. Run the disjoint-support argument through the remaining relevant primes in nondecreasing order of s_p. At prime p, at most N_m(s_p) earlier primes, including the core, have been processed, so U has size at most C₀ N_m(s_p). The s_p+1 eligible phases from one maximal run include a phase avoiding U. Thus every noncore prime can be added, and the construction again retains a subcube of size at least 108^(m−O(m/log m)).

It follows unconditionally that the full depth-selected hub word language is **nonempty at a density-one set of depths**. Indeed, every exceptional sufficiently large m≤X must have a nonempty core. A prime p≤180X+1 can belong to K_m for at most s₀ different integer values of m, all in [L_p−s₀+1,L_p]. There are O(X/log X) such primes. Hence at most O(X/log X) depths ≤X can have empty full banks. In particular there are arbitrarily long consecutive stretches of nonempty depths. This counts word-bank viability, not primes along any tape; it neither precludes infinitely many empty depths nor asserts heredity of any accepted word across different depth banks.
