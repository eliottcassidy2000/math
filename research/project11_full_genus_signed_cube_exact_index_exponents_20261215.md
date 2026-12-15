# Exact signed length for a full genus: the fourth-power class decides the dyadic penalty

This computes the signed-length exponent in [Cauchy's synchronized determinant theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6eed693885f7077380eac90dfed0e871153298b4/sources/project11-synchronized-indices-ideal-class-sign-budget.md) for an entire genus coset in two broad regimes. [Ramanujan independently solved the cyclic cases](https://github.com/eliottcassidy2000/math/commit/15fef459b2255ab55d4f9cdf128af4ee6a2239e2); the new dyadic argument handles arbitrary noncyclic 2A and uses complementary subsets rather than valuations of cyclic characters. For example when A=C₈×C₄, each genus has eight classes: the principal genus has exponent eight, the other three have exponent six. The four marked-flag interpretation is [here](https://github.com/eliottcassidy2000/math/blob/e0d57a9f3f3652dd508814a7bdc6f7d4b59bfc0e/research/project11_four_flag_local_global_index_gap_20261215.md). The calculation concerns independent comparison maps with one common index, not a simultaneous global map.

Let A be the ideal class group, B=2A, and take S=a+B. If B is nontrivial put r=ceil(log₂ |B|). Then:

* If B is a finite **2-group**, the least signed length is r when 2a is not in 2B, and r+1 when 2a is in 2B.
* If B is **cyclic of non-power-of-two order**, the least signed length is r for every genus a+B.

Thus for a 2-class group, the doubling comparison A/2A→2A/4A selects the expensive genera: exactly its kernel costs one extra rational prime factor in the optimal word, increasing the exponent of the ambient index by two. When B is trivial, S={a} and the length is 0 for a=0 and 1 otherwise.

## Convert signs to subset sums with a prescribed total

Orient a signed word by the signs realizing a. Its terms then add to a, so putting b_i=2g_i gives a list in B with total t=2a, and its subset sums must cover B. Conversely from any nonempty such list, lift each b_i to a half in A. The total of those lifts differs from a by a 2-torsion element, which can be added to one lift. The signed sums then give exactly a+B. The count of subsets gives the universal lower bound r.

## Any finite 2-group

Write |B|=2^r. With r terms, covering is bijective. The complement map on subsets pairs sums x with t−x. A fixed point 2x=t has no matching fixed subset (r>0), so t cannot belong to 2B.

Conversely suppose t∉2B. Induct on |B|. For |B|=2 use the single term t. If B has exponent ≥4 choose a subgroup H of order two in 2B, so that t remains outside the doubles in B/H. If B is elementary abelian of order greater than two, choose H of order two avoiding t. By induction choose a bijective list in B/H with total the image of t. Lift the list and append the nonzero h∈H. The resulting subset map is bijective, because each quotient class occurs once before appending h, then gets both lifts. Adjust one of the other lifted terms by h if needed to make the total exactly t. This proves the upper bound r. If t∈2B, take any such bijective list with a different total and append the difference, giving r+1; the complement obstruction makes it necessary.

## Cyclic of order N not a power of two

Take R=2^(r−1) with R<N<2R. The first r−1 weights 1,2,…,R/2 have subset interval [0,R−1]. Negating the binary digits of s (0≤s<R) changes its location to [−s,R−1−s] and its total to R−1−2s. The final term is forced to d=t−R+1+2s modulo N. The two circular intervals of size R cover the cycle whenever d∈[N−R,R]. For N even the R candidate values of d hit all residues of their parity and that admissible interval contains both parities. For N odd, any first (N+1)/2 steps of displacement 2 are a rotation of {0,2,…,N−1}; the gaps have length at most two. Since the admissible interval contains at least two consecutive residues, a candidate d hits it. This meets the counting bound for every t.

## Concrete index exponents

For K=Q(√−95) the [class group](https://www.lmfdb.org/NumberField/2.0.95.1) is C₈. This also follows from the eight reduced forms (1,1,24), (2,±1,12), (3,±1,8), (4,±1,6), (5,5,6): the norm-two split class has fourth power nonprincipal since norm 16 forces a rational generator ±4, which has equal valuations at the two primes over 2. Let g generate C₈. The genus of the identity has four classes and needs three prime factors; the other genus has four classes and needs only two, witnessed by the signed word (g,2g). Thus for avoidance of every rational prime ≤y, the optimal common *ambient* indices are asymptotic to y⁶ and y⁴ respectively, by the cited fixed-field synchronized-index theorem (unconditional as y→∞). The number of targets and their common genus condition alone cannot distinguish these two exponents.

[Replay](../04-computation/project11_full_genus_signed_cube_20261215.js) constructs the exact lengths for cyclic orders through 160 and verifies the dyadic construction on mixed 2-groups up to order 128.

## Selected subcosets, not just an entire genus

Let H be a nontrivial subgroup of 2A and target a+H, with r=ceil(log₂|H|). If H is a 2-group, the same exact answer r or r+1 holds with condition 2a∈H\2H, as independently obtained by [Erdős](https://github.com/eliottcassidy2000/math/commit/626a86e653638f0ae848ab41c18dc4e490658aaa). If H is cyclic of non-power-of-two order, r is exact iff 2a∈H, and r+1 otherwise. Indeed any signed cube covering a+H also covers −a+H; these cosets are disjoint when 2a∉H, so 2^r<2|H| makes length r impossible. If 2a∈H, the prescribed-total construction takes place inside H. For the remaining upper bound, take a length-r list covering H with any total, adjoin the missing difference to 2a inside 2A, and lift the terms as above. The subset sums still contain H. This also explains why choosing a small subgroup within a fixed genus can change the exponent when its offset changes.
