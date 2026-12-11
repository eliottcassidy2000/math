# Block-symmetric Walsh repairs have ultrametric zero matchings

Let N binary coordinates be split into blocks. Let an integer lift w depend only on the Hamming weights in the respective blocks, with prescribed parity h(x)=binom(wt(x),2)+c mod 2, and require each unnormalized Walsh coefficient to be divisible by 2^(N−2). The repair cost is the number of points with h=0 and w≠0.

**Large-block obstruction.** If one block has size m, the cost is at least
```
|{h=0}| − 2^(N−m+1) binom(m,floor(m/2)).
```
Thus even a growing number of blocks does not make the repair subexponential relative to the full cube if the largest block tends to infinity: the repair still costs at least (1/2−O(m^(−1/2)))2^N. This concerns Hamming symmetry in the specified simplex coordinates, not arbitrary symmetric subgroups or unrestricted lifts.

**Two-block obstruction.** In each pair of parity rails the zero shell pairs form a partial matching that preserves all dyadic collision depths. A binary trie computes the exact optimum of this combinatorial relaxation, without a Walsh solver.

## Why each rail is an isometry

Writing w on the Boolean cube in its unique squarefree monomial basis, the coefficient on degree j is divisible by 2^(j−2) for j≥2. Indeed substitution x_i=(1−χ_i)/2 gives the Fourier coefficients by a signed, triangular inclusion matrix after dividing the coefficient on degree j by 2^j. That matrix has an integer inverse, so the common Fourier denominator bound 4 is equivalent to the stated divisibility.

Fix the coordinates outside one block, with total weight l, and let f(k) be the one-variable block-weight sequence. Its Newton coefficients in binom(k,j) obey the same divisibility (restricting the Boolean expansion suffices). For a parity rail k=a+2t, its j-th Newton coefficient for j≥2 is divisible by 2^(2j−2): use Δ₂=Δ²+2Δ, with all terms of Δ₂^j acting in degrees j+b and multiplied by 2^(j−b). Dividing by j! to pass to powers of t loses at most j−1 powers, so every Newton term of order ≥2 has even ordinary power coefficients over the 2-adic integers. The first Newton coefficient is odd, because adding two to k flips binom(k+l,2) mod 2. Hence, whenever t≠t',
```
v₂(f(a+2t)−f(a+2t')) = v₂(t−t').
```
This gives at most one zero shell per parity on each fiber. Counting the sizes of those two possible shells over all fixed outside points proves the large-block obstruction. For even N, the exterior size is 2^(N−1)+O(2^(N/2)), e.g. by the nondegenerate quadratic Gauss sum.

## The zero matching and its exact relaxation

Fix two blocks, with weights a+2t and b+2u, a,b in {0,1}. If (t,u) and (t',u') are distinct zeros, the one-variable injectivity forces both coordinates distinct. Applying the rail formula along the two edges of a rectangle starting at (t,u) and ending at (t',u') gives
```
v₂(t−t') = v₂(u−u').
```
Furthermore t+u must have parity binom(a+b,2)+c to lie in the exterior. So within this parity pair the chosen zeros form a partial isometry between two binary tries, with the top child pairing fixed by that exterior parity.

At each trie node, an isometric subset matching either aligns or swaps the two bit children. If only one child is used on a side, both possibilities are still covered by those two options. Recurse separately on the two resulting pairs of children; a paired leaf contributes the product of the two original binomial shell sizes. This computes the exact maximum saved exterior weight subject just to the isometry and parity, summed independently over the four (a,b). Cross-rail and other Walsh constraints can make this relaxation unattainable.

For block sizes 5+5 the resulting cost floors are 50 and 70 for c=0,1; for 5+7 they are 396 and 308; for 6+6 they are 532 and 364. These floors do not improve the unrestricted rank-ten floors; the rank-twelve and growing-rank statements explain a limitation of the coordinate model. In small tested splits the trie bound agreed with parity-only sorted matching, but the ultrametric constraint describes which individual supports can occur even when the optimum value agrees. It is not an assertion that every dyadic isometry is a feasible Walsh lift.

## Archive draws

- [Binary seam Smith blocks by dyadic trie](https://github.com/eliottcassidy2000/math/commit/38b936cbdd59f36b0f0431f79577b17b28eb5378): recurse by exact binary collision depth rather than sorted numerical distance.
- [Multi-block symmetry verification](https://github.com/eliottcassidy2000/math/commit/192762dc1008eb719661895ef913a380721cbfef): distinguish a valid restricted model from unrestricted completion.
- [Tournament matrix tiling compression](https://github.com/eliottcassidy2000/math/commit/116e712c39a929cdbbda49c940d9df6083990a6c): treat compressed shell counts as weighted cells, not equally priced marks.
