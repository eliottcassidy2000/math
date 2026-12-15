# Adaptive XOR verification of the three-mark guard at every fault budget

[Euclid’s combined-envelope witness cube](https://github.com/eliottcassidy2000/math/blob/4f36720970f7f42e64c14fcc5892bd718a8d2d5e/research/gilbreath_248_guard_mixed_envelope_exact_three_marks.md#noisy-verification-of-the-actual-passing-report) has seven unsafe nonzero edit combinations and one actual passing row. Three named flags, when all zero, suffice to certify passage in the full supplied model. This is a verifier accepting the actual passing row and rejecting every failure; it may reject a different passing row. Allowed reads are XORs of named height-departure flags, with repeats, at most e arbitrary wrong replies and s erasures.

**The exact adaptive price is**
```
g(e+1) + e + s,   g(d) = d + ceil(d/2) + ceil(d/4).
```
The exact fixed price from the preceding result is g(2e+s+1). Thus one erasure costs 4 adaptive as well as fixed; one lie costs 5 adaptive versus 6 fixed; two lies cost 8 adaptive versus 10 fixed. This is not the price of named reads alone, and it does not certify the prime-row input envelopes.

## A general adaptive zero-test identity

On any finite-field coordinate vector, let b(d) be the least length of a fixed allowed linear bank at which every nonzero vector changes at least d answers relative to zero. Assume the same allowable reads can be repeated, and that honest zero is known (a known affine baseline can be subtracted). Then the exact adaptive cost of zero versus nonzero is **b(e+1)+e+s**.

*Upper bound.* Take an optimal fixed distance-(e+1) list. Ask its first query and advance only on a reported zero; otherwise repeat the same query. Ignore erasures and reject as soon as there are e+1 nonzero replies. If the list is completed, its selected zero replies would require e+1 lies for every nonzero input, so accept. A rejection uses at most b(e+1)−1 zeros and e+1 nonzeros. An acceptance uses b(e+1) zeros and at most e nonzeros. Either can also use s erasures.

*Lower bound.* Give s erasures, then follow the reference zero transcript for b(e+1)−1 nonerased queries. The definition of b gives a nonzero input changing at most e replies on that path. Give truthful replies for that nonzero input on the next at most e queries, with each query determined by the preceding reported answers. The reference zero input needs at most e lies on this suffix, while the nonzero input needs at most e lies on the prefix. No correct algorithm can stop before distinguishing the two. If the algorithm tries to stop during the prefix, the identical argument on the shorter prefix already rules it out.

## Transfer to the stepped guard

For the lower bound, every possible named-flag XOR restricts to a linear read on the three disjoint synthetic edit directions, and every nonzero combination fails the fixed guard. For the upper bound, use any three certified named flags. A binary three-dimensional bank of minimum distance d has exactly g(d) reads, by the puncturing and simplex constructions in Euclid’s proof. Thus the lower and upper use the same dimension but do not require the whole safe fiber to be three-dimensional. By contrast, the [192-digit ternary pencil zero test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0d6bcb7d0abeebb723d57149521af79968116f28/research/project11-exact-nested-subbank-census-fixed-right-rim.md#adaptive-zero-test-on-the-same-marked-rim) uses a 193-read odd barbell as its distance-two bank, retaining all marked right links and giving 194 in the one-lie case. Nothing in this comparison assumes the two underlying arithmetic charts are the same.
