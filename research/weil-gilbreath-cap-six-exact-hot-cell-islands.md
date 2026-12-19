# Cap six: exact hot-cell islands on actual consecutive primes

**Proved for consecutive-prime windows with maximum ordinary gap six, above 5.** The [cap-three Pascal carry gate](https://github.com/eliottcassidy2000/math/blob/5cff71836d26a66dc656e65fb93bf61388ea1f9a/research/littlewood-gilbreath-cap-three-pascal-carry-and-prime-gate.md) makes all mixed windows binary. The homogeneous-parity exception has a complete finite geometry: the whole normalized half-gap triangle is binary from depth 4 onward, and there are at most eight earlier hot cells per gap of size 2. Eight is attained by actual adjacent primes.

Apply the cited gate separately to the ancestor interval of each cell. Any interval with both gap 4 and an odd half-gap gives binary output. A constant interval has zero at positive depth. The only potential hot cells therefore have pure 2/6 ancestors and positive depth. A maximal island with ordinary gaps 2 or 6 contains at most one 2: modulo 3 a step 6 preserves the residue, and a step 2 has only the transition 2→1 on unit residues. Also at most three steps of size 6 can occur in a row, since five prime sites would cover mod 5. Thus an island with any hot cells is uniquely marked by its gap 2 and is of shape 6^l,2,6^r with 0≤l,r≤3. Different marked islands have disjoint ancestor sites on the gap tape, being separated by a gap 4.

A subinterval of n≥2 gaps containing the 2 at zero-based position j has normalized tape all 3 except for a 1 at j. Subtracting the common 3 and reversing signs leaves the same first absolute-difference row as a lone pulse of height 2, so the apex after n−1 folds is
```
2 · (binom(n−1,j) mod 2).
```
It is hot exactly when j is a binary submask of n−1. At n=5,6,7 the allowed positions are respectively j=1,2,3; j=2,3; and j=3. None is a submask. Larger n is impossible by the island bound. At n=2 both positions qualify; at n=3 only the outside positions; at n=4 all four positions. Consequently the exact positive-depth hot count of an island is
```
[l≥1]+[r≥1]+[l≥2]+[r≥2]
+ max(0, min(3,l)−max(0,3−r)+1).
```
For a finite observation window, take the island lengths truncated at the observation boundaries. Sum these counts over its marked islands to get the exact number of hot cells in the entire triangle, excluding the input row. At the maximum l=r=3 there are respectively 2,2,4 hot cells at depths 1,2,3, and none later. The actual consecutive primes
```
344231, 344237, 344243, 344249, 344251, 344257, 344263, 344269
```
attain this maximum. An Eratosthenes scan through 10,000,000 found a witness for each of the sixteen possible (l,r), and direct integer folding separately checked the formulas on all sixteen.

This uses the mark rather than just the histogram, as in the [shared-address integer lift](https://github.com/eliottcassidy2000/math/blob/56ff2b0b38ad23838a76d0b009e11951505165ca/research/euler-gilbreath-shared-residue-exact-integer-wake-decimation.md); the short island itself uses a [repeated-gap primorial price](https://github.com/eliottcassidy2000/abstract-structures/blob/572987bba2c90792d85dc4d04e2a5b2444d3115d/concepts/local-update-global-read/gilbreath-repeated-gap-blocks-dyadic-rigidity.md); and the exact count supplies a localized counterpart to the [active-clock hot-input debit](https://github.com/eliottcassidy2000/math/blob/509ab0083edc8f57d0c60ca3deb863fb8d495113/research/littlewood-gilbreath-left-pascal-support-and-exact-wall-debit.md). None removes the cap-six hypothesis or constrains how a larger actual gap interacts with a neighboring island.
