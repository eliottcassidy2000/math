# Moore-57: a double star with one subdivided center edge also fails

Conditional on a hypothetical degree-57 Moore graph in the rooted balanced marking. The [double-star cross-plane veto](https://github.com/eliottcassidy2000/math/blob/a383ec3a162cd10061e0d45512f7cb6c25671ac3/research/littlewood-moore57-double-star-cross-gram-veto.md) extends to the diameter-four tree consisting of a center path a–b–c, k≥1 leaves attached to a and l≥1 leaves attached to c, with **no** leaves attached to b. Both spanning and nonspanning cases are excluded. A middle center with additional leaves is not covered here.

The [local diameter-four carry theorem](https://github.com/eliottcassidy2000/math/blob/89241c25558d1ffd8a0766f2a04982c2be070f48/research/heraclitus_moore57_spanning_tree_two_carries_and_spanning_double_star_veto.md) makes every exchange in this component a multiple of four, regardless of other components. Make all mixed edge correlations positive by switching signs on the tree. Siblings have identical transported vectors at their parent (the unique nonclean route is forced to correlation ±1). Moreover for any opposite leaf pair the only exceptional routes go through a and c, and their sum is an even integer of magnitude strictly less than two. They cancel. Thus all leaves have one common edge magnitude α and the clean correlations from left leaves to c are a common sign w, while the signs from right leaves to a are −w. Put β=A_ab, δ=A_bc, γ=1−α², η=1−β², θ=1−δ². All three mixed magnitudes belong to {1,3,5}/7.

## The rectangular cross block loses exactly one leakage direction

On the two sides of the tree bipartition, compress to the orthonormal blocks (normalized left leaf sum, normalized right leaf sum,b) and (a,c). They individually reduce the leakage Gram G; there is no leakage coupling to other mixed components, or to sibling contrasts. Write their matrices as
```
G_o = [[kγ, 0, √k h₁], [0, lγ, √l h₂], [√k h₁, √l h₂, η+θ]]
G_e = [[kγ+η, j], [j, lγ+θ]].
```
Here h₁,h₂ are the leaf-versus-middle-center leakage pairings at the respective parents, and j is the pairing of the two outer centers at b. They come from signed vectors in the usual G=56I−A−A² leakage construction. The cross block of A is
```
M = [[√k α, √k w], [−√l w, √l α], [β, δ]].
```
Since AG=GA, G_o M=M G_e. The top two rows of M have determinant √(kl)(α²+1)>0. So G_o restricted to the two-dimensional image of M has the trace of G_e. But the entire trace of G_o is already equal to the trace of G_e. Consequently the one-dimensional complementary eigenspace is in ker G_o.

Taking the Schur complement of the first two diagonal entries gives
```
(η − h₁²/γ) + (θ − h₂²/γ) = 0.
```
Both summands are nonnegative by Cauchy at their respective parents, so both are zero. This forces the two local leakage comparisons to saturate simultaneously.

## The carry turns saturation into an impossible kernel vector

For the comparison of a left leaf and b the unique two-mixed route through a has correlation αβ+h₁. The other 55 terms in the route equation, including the direct clean step, have odd numerator when expressed over seven. Thus if α=A₀/7 and β=B₀/7, then 49h₁ is integral and
```
49h₁ ≡ 7−A₀B₀ (mod 14).
```
The same holds for h₂ with δ. Saturation gives (49h₁)²=(49−A₀²)(49−B₀²). The numbers 48,40,24 have different squarefree parts, so this is a square only if α=β. Similarly α=δ. The congruence now forces h₁=h₂=+γ, since +γ has the indicated class and −γ does not.

It follows that the kernel vector (−1/√k,−1/√l,1) of G_o must be perpendicular to the image of M. Its pairing with the first column of M is −α+w+β=w≠0. This is the contradiction. No full-support classification, census, or assertion of Moore-57 nonexistence is being made.
