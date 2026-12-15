# Torsion semigroups classify cyclic binary Smith areas at noncoprime density

This extends the [coprime numerical-semigroup dictionary](https://github.com/eliottcassidy2000/math/blob/986f7b13e012969e1307e7ecee35de4c465d9e84/research/marked-smith-binary-discriminant-gap-numerical-semigroups.md) without discarding the multiple marked cuts at a common residue.

Let a cyclic binary word have n positions, k ones, and prefixes S_j. Put g=gcd(n,k), b=n/g, a=k/g, with 0<k<n. Keep the additive group
```
G = Z² / <(n,k)>,   height([j,s]) = aj−bs.
```
The height map is onto Z with kernel C_g. Let G_+ be the nonnegative-height monoid. There is a bijection between valid marked words (every prefix a lightest cyclic window) and **finite-complement submonoids H of G_+ containing both [1,0] and [−1,−1]**. The area deficit from the mechanical word is exactly |G_+\H|.

For a word set H={[j,s]:s≤S_j}; the description is independent of representative by periodic extension, and superadditivity proves closure. The generators are in H because the first bit is zero and the last is one (every one-position window and its complement are tested). Conversely choose representatives 0≤j<n. Since the sum of the two marked generators is [0,−1], and the complement is finite, membership at each j is a downward ray with a finite top S_j≤floor(aj/b). The identity makes S_0=0. The two generators force 0≤S_(j+1)−S_j≤1, and closure forces superadditivity. Counting missing elements in these n rays gives precisely the area deficit. For g=1 the group reduces to height alone and the two generator heights are k and n−k, as in the coprime result.

## Exact periodic reduction

The height-zero part of H is a subgroup T≤C_g: it is a finite submonoid of a group. Every layer of H is a union of T-cosets. Thus H descends under G→G/T, with genus divided by |T|. Conversely pullback multiplies genus by |T|. The subgroup generator is the class of ((n/|T|),(k/|T|)); invariance is exactly period n/|T| in the binary word. In particular a primitive aperiodic word has T={0}, so starts by missing g−1 zero-height elements. This rederives the first area gap through the possible period quotients and makes the mark-retention explicit.

## Small-genus layer theorem

Let δ=|G_+\H| and take a missing element at height F. Pair every element x of heights 0,…,F with the missing element minus x. Neither summand can have negative height, and at least one summand is missing. Each height layer has g elements, so g(F+1)≤2δ. Hence if both generator heights a,b−a exceed floor(2δ/g)−1, their membership is automatic: all genus-δ finite-complement submonoids in the abstract height group Z×C_g occur, independent of which interior density gives the group.

At fixed primitive period, **if g−1≤δ<3g/2**, only heights zero and one can have holes. Exactly g−1 are forced at height zero; any subset of the remaining height-one layer can be absent, except the named generators at height one. Thus the exact number of primitive marked words in that range is
```
binomial(g−m, δ−g+1),
```
where m is the number of distinct named generators of height one. Take zero if the lower argument is out of range. All these subsets give submonoids because two positive heights sum to at least two. The full near-top inventory also includes pullbacks from proper period divisors; these are disjoint by their exact height-zero subgroup. For example at n=15,k=6 (g=3, density 2/5), the primitive deficits 2,3,4 have counts 1,3,3; there is one further deficit-3 word of period five (an exhaustive 15-bit replay agrees). This is an exact finite description of noncoprime words, not a Smith computation on Project 11's named quotient.

Compare the independent [exact-period support](https://github.com/eliottcassidy2000/math/blob/07bb7d80f07c723d00667ae20d7137448d74bb13/research/marked-smith-binary-all-deficits-at-exact-period.md) and [first two layers](https://github.com/eliottcassidy2000/math/blob/cda682961b792fe27cfe133929d66a2a3c4998d6/research/marked-smith-noncoprime-binary-torsion-semigroup.md); the gap-pairing bound here gives the entire first-height band and a stable arbitrary-genus regime.
