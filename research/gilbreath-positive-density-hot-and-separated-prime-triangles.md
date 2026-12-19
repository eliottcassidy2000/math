# Positive density of unedited prime triangles with all cells hot and separated

The [guarded Shiu exit](https://github.com/eliottcassidy2000/math/blob/a69df7513a72e3d567e22c543eed7f481fed9eb4/research/weil-gilbreath-shiu-two-sided-near-rankin-guard.md) gives arbitrarily late hot prefixes at the *end* of a congruent run. There is a separate positive-density result which needs no exit or guard. For every fixed m and H, a positive lower proportion of primes end a consecutive window of m+1 odd primes such that the **entire m-gap absolute-difference triangle has positive heights, all divisible by H and pairwise distinct**. In particular its right edge is the first m entries of the actual full right frontier, all at least H. The rest of that frontier and its apex are not controlled.

More generally, within the counted congruent-prime windows of bounded logarithmic span, any finite bank of nontrivial translation-invariant linear relations on the named primes removes an asymptotically negligible fraction.

## A positive supply, and a codimension-one exclusion

Apply [Maynard, *Dense clusters of primes in subsets*, Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3) with fixed q=2H and any reduced residue a. For fixed m this supplies ≫_(m,H) pi(X) strings of m+1 consecutive primes p_0,...,p_m with all p_i congruent to a mod 2H, p_0<=X, and diameter at most log X (fix the theorem's span parameter). Their half-gaps and all iterated absolute differences are multiples of H.

Write the primes in a window as p_0+h_i, where h_0=0 and 0<h_1<...<h_m<=log X. Fix an integer linear form on the named primes whose coefficients sum to zero and are not all zero. As a condition on h_1,...,h_m it is a nonzero linear equation, since a nontrivial form cannot have only its initial coefficient nonzero. At most O_m((log X)^(m−1)) shift tuples satisfy it.

For each fixed tuple of distinct shifts, the standard [Selberg prime-tuple upper bound](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) for all p_0+h_i to be prime is
```
O_m( X/(log X)^(m+1) · (log log X)^O_m(1) ).
```
This is uniform here: sieve up to a sufficiently small fixed power of X; the only local factors exceeding the usual distinct-shift factor for primes >m+1 are at divisors of the nonzero product of shift differences, of size at most (log X)^O_m(1). Their total product is bounded by the displayed polylogarithm (even a cruder Euler product over all primes up to that bound suffices). Starts where one of the claimed primes is at most the sieving limit contribute a negligible additional term, or one can first discard starts below X^(1/2) and sieve with a smaller limit. No lower-bound prime-tuple conjecture is needed.

Multiplying by the constrained shift count gives O_m(X/(log X)^2 (log log X)^O_m(1))=o(pi(X)), and finite unions obey the same bound. This count includes all shifts, so it remains valid after restricting to the congruence class or to actual consecutiveness. The map from initial to final prime is injective, and windows crossing X change the final-prime count by at most O(log X).

## The actual comparisons

For any fixed sign itinerary of the absolute values, twice a triangle entry is an integer linear form in the consecutive primes of its source interval. Its coefficients sum to zero and both extreme coefficients are ±1: each extreme comes from only one branch of the dependency triangle. There are finitely many possible forms at fixed m. Thus every zero entry satisfies a nontrivial equation from this finite bank. Distinct entries correspond to distinct intervals. For any two intervals, at least one has an extreme index outside the other; at that index the difference of their branch forms has coefficient ±1. So an equality between distinct entries also satisfies a nontrivial equation. Exclude this finite union and keep a positive lower proportion of windows. Their nonzero distinct heights, being multiples of H, are separated by at least H.

The argument strengthens the [prime tags](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md) in a different direction: it does not prescribe comparison winners, but obtains positive lower density and simultaneous spacing of every cell in a bounded window. The [exit-residue argument](https://github.com/eliottcassidy2000/abstract-structures/blob/7ee7a6ca2555b042c02a0c88ff3ab0912b1d808d/abstract-concepts/gilbreath-shiu-exit-hot-prefix-efficient-guard.md) has one forced folded class controlling the new row; here the windows are already interior to one congruence class. Neither gives an infinite hot strand to the prime-2 wall.
