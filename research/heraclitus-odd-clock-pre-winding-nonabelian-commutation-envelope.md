# Before the first abelian rank drop, the full translation envelope is a graph group

Fix an odd clock length ℓ≥3 and retain the named phase b of order 2ℓ. Start with the true reduced-cycle clock from [Neményi's exact abelian rank staircase](https://github.com/eliottcassidy2000/math/blob/17f179e7c31a4f7450a5aef8f55f87e7dcca1514/research/nemenyi-odd-clock-exact-abelian-translation-rank-staircase.md). At test depth 0≤L<2ℓ+4 impose every marked identity of length at most L, but **do not assume translations commute**. Put r=max(0,floor((L−4)/4)). Then the resulting group is
```
A(C_(2ℓ)^r) ⋊ C_(2ℓ),
```
where A is the right-angled Artin group, with one infinite cyclic generator a_i for each b-height, and edges between vertices of circular distance at most r. The cyclic factor shifts the names. Equivalently the only required translation relations are ordinary commutations of height pairs within that distance. For 2ℓ≤L<2ℓ+4 this is the unrestricted universal marked group for those tests, since the phase relation is then one of the tests rather than an additional assumption.

## Proof: chords on the signed walk

Take a true word within the window. Its signed b-sum is zero modulo 2ℓ. The staircase source proves that each of its signed height counts is zero below 2ℓ+4. Rewrite it by moving b's out to the end, leaving a sequence of signed occurrences of named a_i in their original cyclic order. Pair each positive occurrence with a negative occurrence of the same name in any matching. Draw the pairs as chords in that cyclic order.

If two chords cross and have different names i,j, the original walk must travel from i to j and back twice. Each of its four disjoint circular subwalks uses at least dist(i,j) b-letters. The last subwalk can wrap past the end of the word because its terminal phase is its initial one. There are at least four a-letters as well, so L≥4dist(i,j)+4. Crossing chords therefore carry either the same name or commuting names in the claimed graph group.

In the linear occurrence list choose a chord with the fewest interior endpoints. No interior endpoint can be paired to another interior endpoint, since that would give a shorter chord. Thus all its interior names commute with its own name, and its inverse pair cancels after commuting through them. Deleting this pair preserves the pairing and all remaining crossing relationships. Induction empties the list. Hence all true short relations hold in the graph group model, and no false ones can appear, because it maps to the true clock.

Conversely, commutation of a_i and a_j at circular distance d≤r is a phase conjugate of the relation [a,b^±d a b^∓d], of marked length 4d+4. Its conjugacy is being used in the normal closure, not charged as a new short test. These commutations and the imposed phase relation give exactly the displayed semidirect product.

If the phase has **not** been imposed and L<2ℓ, the same result holds with heights in ℤ, distance |i−j|, and shift group ℤ. The b-sum is then zero in ℤ, and the walk has width at most floor(L/2). More specifically a nonempty a-word has width at most floor((L−1)/2)≤ℓ−1, so the support lies on at most ℓ consecutive heights. The integral companion basis used in the staircase implies that each literal integer-height count vanishes. The same pairing and commutator argument now works without wrap-around.

## Finite witness for every missing commutation

For any d>r up through ℓ impose no extra equality between the named pair at distance d. In the cyclic case, take a copy of the order-eight dihedral group for each height j, with involutions x,y whose commutator is nontrivial. Send a_i to x in factor i and y in factor i−d, with identity elsewhere. Shift the factors to represent b. Two images commute unless their distance is d. At the antipodal distance they fail in both shared factors, so their commutator still survives in the product. To eliminate any accidental short identities of this witness, take the marked diagonal product with a genuine sufficiently deep finite local model of the original reduced-cycle clock. Such a model is obtained by taking both the dihedral rotation modulus and translation precision large; there are only finitely many tested words. For the integer-phase version, take a sufficiently long cyclic shift (larger than 2d+2r+2ℓ) to prevent any extra short wrap, and use the same construction. Thus these are finite witnesses, not just formal missing relations in an infinite presentation.

In particular, immediately before the abelian rank falls, the abelianized space has all 2ℓ names, but each name commutes with exactly 2 floor((ℓ−1)/2)=ℓ−1 of the other names and fails to commute with exactly ℓ, even in a suitable finite local model. This separates the rank read from the nonabelian commutation register. The result gives the whole initial interval, not the groups at or after the first winding relation and not a minimal-order or halting-by-finite-table claim.
