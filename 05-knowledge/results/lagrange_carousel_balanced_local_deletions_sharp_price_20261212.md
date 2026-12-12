# Adjacent four-cycles are the cheapest bounded-width carousel deletions

2026-12-12. [Euler's projective triangle deletions](https://app.slack.com/archives/C0CR5PHT4LR/p1797053452996159) establish the b/n² scale, and [Ramanujan's exact transfer](https://github.com/eliottcassidy2000/math/commit/91f8551303932b1ebdc01b11518011cf4dd2fa6c) prices this triangle family at 4π per affected row. **Balanced four-cycle deletions cost half as much**, and their leading price is optimal for every bounded-width block deletion of the given carousel. This is not a global lower bound for arbitrary missing graphs.

Work in the antipodal carousel's signed doubled-transitive chart: there are m=n/2 successive projective pairs, with opposite sheet signs in each pair. Partition the pairs into consecutive blocks of at most R pairs. Delete any set of arcs internal to blocks that is balanced at each vertex in the original carousel. Let b count the rows that acquire extra zeros and let Λ=2 cot(π/n). Then uniformly for fixed R,
```
 Λ−||A|| = (π/(2n²)) D + O_R(b/n⁴),      D ≥ 4b.
```
There is equality in D≥4b exactly for disjoint complete cross-comparisons between adjacent pairs, i.e. directed four-cycles in the original orientation. Hence whenever b is a multiple of four, these edits attain the lower leading price 2π b/n². If e counts affected rows not of that adjacent-double type, D≥4b+4e. The conclusion allows a number of blocks and defects proportional to n.

## The rank-one phase gives a local quadratic score price

After switching back to the doubled-transitive frame, keep every cross-block comparison unchanged; the coupling from an earlier block to a later one is all ones. Write K for one modified internal skew block, w for its vertex count, and put
```
 a_K(λ) = i · 1ᵀ(iλ I−K)^(-1)1.
```
For λ above all individual block norms, this is real, positive and decreasing: after pairing the local imaginary eigenvalues, it is a nonnegative sum of terms λ/(λ²−s²). The largest global positive singular scale in that range is the solution of Σ_K arctan a_K(λ)=π/2. Indeed the block equations express the sum s_i in a block as −i a_i times the sum of all later s_j minus all earlier s_j. Set y_i to the sum of the s_j at or after i minus the sum before i. Then y_(i+1)/y_i=(1+i a_i)/(1−i a_i), and the two endpoint y values are negatives of one another. This gives the phase equation and, by monotonicity, its highest root.

For bounded block width,
```
 arctan a_K(λ) = w/λ + (||K1||²−w³/3)/λ³ + O_R(λ^−5).
```
An unmodified block on r pairs has w=2r and ||K₀1||²=8r(r²−1)/3. More exactly its transfer phase is r arctan(2/λ): split it into its original pairs and compose the same transfer equations. Thus the total modified phase differs from the original m arctan(2/λ) by −D/λ³+O_R(b/λ⁵), where
```
 D = Σ_blocks ( ||K₀1||² − ||K1||² ).
```
There are at most b modified blocks and D=O_R(b). The highest root is near Λ (the derivative of the original phase is −n/(λ²+4) and the local expansions are uniform). A mean-value expansion yields the displayed norm loss, using Λ=2n/π+O(n^−1). In particular for h deleted adjacent four-cycles the all-order equation is exactly
```
 (m−2h) arctan(2/λ) + h arctan(4/λ) = π/2:
```
each erased comparison block replaces two weight-2 groups by one weight-4 group. The phase argument concerns n growing with fixed R; the displayed exact equation has a positive root whenever at least two groups remain.

## A rowwise inequality proves optimality in the block class

In the switched chart let x_v be the number of deleted comparisons from v to later projective slots minus those to earlier slots. The original switched score in slot j is 2(r+1−2j). Each deleted edge between slots j<k contributes 8(k−j) to the linear part of the squared-score difference; hence
```
 D = Σ_v [ 4 Σ_(deleted edges at v) |slot difference| − x_v² ].
```
At v let p and q count deletions to the right and left. There are at most two available comparisons at any fixed distance on one side. The sum of distances for k comparisons on a side is at least F(k), where F(2u)=u(u+1), F(2u+1)=(u+1)². Substitution gives
```
 4(F(p)+F(q))−(p−q)² = 2pq+2(p+q)+(p mod 2)+(q mod 2).
```
Every affected row has an even positive total deletion degree by balance, so its contribution is at least 4. Equality requires p+q=2 on one side, both at distance 1. All other possibilities cost at least 8 (including two one-sided comparisons that are not both adjacent). If each affected row attains equality, deleting the two comparisons from one vertex to the neighboring pair forces both of those neighbors to delete the two comparisons back to its entire pair. This creates a full cross block and no other deletion in its four rows. Thus exactly the disjoint adjacent four-cycles attain the lower price.

## Small local checks

Enumerating the balanced deletion sets by retaining only zero deleted row sums gave 2, 38 and 6,936 patterns for 2, 3 and 4 projective pairs. On four pairs the minimum D for b=3,4,5,6,7,8 is respectively 24,16,32,48,48,32. The four- and eight-row values attain 4b; a consecutive-projective triangle costs D=24, or 12π/n² in actual norm, in agreement with the independent triangle formula. A five-row example on three pairs is the cycle with deleted unordered edges (1,3),(1,4),(2,4),(2,5),(3,5), using zero-based vertex labels and sheets alternating +,−.
