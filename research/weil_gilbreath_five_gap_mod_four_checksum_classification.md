# All four-symbol linear apex checks on the five-gap chamber

The [five-word chamber census](https://github.com/eliottcassidy2000/math/blob/260f8f4a41b4113be83c2cd18592eef251d0d920/research/gilbreath-five-gap-full-chamber-checksum-mod-four.md) finds two disjoint mod-four checks. They in fact account for **all parity patterns** of linear four-symbol checks on that chamber. Exact here means that the two apex-eight words are merged and the other three apexes have separate outputs. This is not a claim about all gap bags.

The middle gap is fixed and can be dropped as an additive constant. In half-gap units, use the coefficient vector (a,b,c,d) on positions (1,2,4,5), modulo four. The exact criterion is
```
a ≡ d (mod 2),   b ≡ c (mod 2),   a ≠ b (mod 2).
```
There are 32 numerical coefficient vectors: eight with support two, sixteen with support three, and eight with support four. In particular any two-position four-symbol check must use **the two ends** or **the two inner positions**, with odd coefficients on both. There is no other support-two possibility.

To prove this, take the words in the order from the pinned census:
```
 (3,1,6,5)  (6,3,5,1)  (6,1,5,3)  (5,3,6,1)  (5,1,6,3)
```
with raw apexes 8,6,2,12,8. Subtract the first word's output from all outputs. The fifth-minus-first difference is 2(a−d), so the two apex-eight words merge iff a≡d. The fourth-minus-first difference is 2(a+b), so it must equal 2. The second and third differences are −a+2b−c and −a−c+2d modulo four. They have to be the two different odd residues; this requires a+c odd, and their difference is automatically 2 once a+b is odd and a≡d. These give the criterion and count. In particular the apex 12 is always separated from apex 8 by the unique nonzero nonunit residue 2.

## Exact erosion boundary on raw labels

With one **erased gap label at a known position**, the two checks can be prewired on disjoint supports, and at least one is computable. Two prewired checks are necessary in that access model: every exact linear check has at least two active positions, so a single prewired form can be disabled by deleting one of them. With two raw erasures no strategy works, even one allowed to inspect all the surviving labels: take the second and third words. They differ only at gap positions 2 and 5, and their apexes are 6 and 2. Erasing those positions gives identical raw information. The same pair rules out correcting even one arbitrary raw-label lie, by giving one of its two differences to each word. These statements do not count report-level faults on independently computed checks.

If half-gap normalization is unavailable, the least raw modulus for a single additive check is **5**, not 8. All raw slopes on this chamber are even, so n≤4 leaves at most three possible residues. The endpoint raw sums are 16,14,18,12,16, which separate exactly the four apexes modulo 5, and the inner raw sum is the complement in the constant total. Thus rank two is already attainable at the least raw modulus; every single position has a cross-apex collision even over the integers.

Finally the endpoint success is specific to the numerical bag, not the linear sign chamber alone. The half-gap bag {1,3,6,8,25} has exactly the same five rank-order permutations for this sign word, but (3,1,25,8,6) and (8,3,25,6,1) both have endpoint sum 9 and apexes 7 and 3 in half-gap units. This is certified by the same 120-permutation replay as in the census note. There is no unconditional endpoint-sum rule for every bag with the same rank chamber.
