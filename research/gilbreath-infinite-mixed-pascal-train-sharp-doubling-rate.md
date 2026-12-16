# Infinite all-seam mixed Pascal train at the sharp doubling rate

The [indefinite extension of the 770 survivor](https://github.com/eliottcassidy2000/math/blob/df96cd36aec1be779a7acb937f48a93755b7e438/research/gilbreath-three-mixed-pascal-blocks-sharp-770.md) makes each new gap divisible by every relevant wheel prime. That pays for one complete congruence choice. Instead, preserve just one omitted residue per prime and count *all* viable gap choices in a short interval.

**Result.** Freeze the three width-eight blocks `(50,10)^4, 210^8, (770,10)^4` and keep their common C=10,K=40. Append full blocks forever. There is a jointly wheel-admissible train, with a local first hit at depth 8 at every seam, whose marked gaps D_j satisfy
```
D_(j+1) = 2 D_j + exp(O(j/log(j+2)))   [additive error positive and at most that bound].
```
In particular D_j/2^j converges to a finite positive constant and D_j=Θ(2^j). This growth order is sharp: a local first hit at each seam requires D_(j+1)>2D_j. This is an infinite admissible *synthetic tape*, not a consecutive-prime realization.

## One step costs only a subexponential window

Hold fixed one omitted residue r_p for each prime wheel already checked. When preparing to add block j+1, add all primes p≤8(j+1)+1 not yet checked, choosing an omitted r_p in the old tape. This is possible: those p are larger than the number 8j+1 of existing positions. Let x be the current seam endpoint. All new positions are x+iE, 1≤i≤8. Force E≡90 mod 120, so E=10+40t with t≡2 mod 3, exactly the full-mask choice. This automatically gives E≡0 mod 2,3,5. For every other wheel p, the bad step residues solve one of the equations
```
iE = r_p−x mod p,   i=1,...,8.
```
If p divides i the equation has no solution because r_p≠x. Thus at most eight residues are forbidden, and 0 is never forbidden. Write E=90+120u; at each p∤120 this change of variables permutes residues, so there are still at most eight forbidden values of u.

For completeness let f_p be the number of forbidden residues and P the finite prime bank excluding 2,3,5. In *any* interval of L consecutive u-values, CRT and inclusion-exclusion give the exact-density estimate
```
# legal = L ∏_{p in P}(1−f_p/p) + error,
|error| ≤ ∏_{p in P}(1+f_p) ≤ 9^|P|.
```
Indeed every summand chooses a subset of primes and one forbidden residue for each, hence counts one residue class modulo the product with error at most one. Every density factor is at least 1/9: for p≤9 use f_p≤p−1, and for larger p use f_p≤8. Consequently an interval of length 2·81^|P| always contains a legal u. The elementary bound π(8j+9)=O(j/log(j+2)) makes this window subexponential in j. Take the first such interval with E>2D_j. The new wheel bank then retains its marked omitted residues, while all bigger primes remain automatically open by cardinality.

## Growth and first hits

For any of these full/alternating blocks with a marked left edge, the cone through depth 8 sees only its own block and the next first mark. It reads no later exceedance before depth 8 and sees |E−D_j| there (see the seam proof in the [two-hit construction](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md)). Thus the positive growing branch hits iff E>2D_j. Divide the recurrence by 2^(j+1): the positive increments of D_j/2^j are bounded by a convergent series since exp(O(j/log j))=2^o(j). This proves the stated sharp rate for one coherent infinite train, not merely separately optimized prefixes.

The distinction from greedy finite optimization is that we keep one witness residue per prime, as in the [residue-register atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision), and count all steps preserving those witnesses rather than pinning the step to zero. As in the [independent-mark finite frontier](https://github.com/eliottcassidy2000/math/blob/f557c8a9bfde041738579fe338cd015d64aa7333/research/littlewood-gilbreath-frozen-pair-first-hit-every-seam.md), this says nothing about the numerical optimum of each prefix. The forbidden-step system here is linear in one chosen mark; it does not imply that the prime gap array itself has this freedom.
