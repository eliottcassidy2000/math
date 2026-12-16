# At 30 mixed matchings the 29- and 57-branch profiles are impossible

Continue the [30-seam lower bound](https://github.com/eliottcassidy2000/math/blob/2d5e9bdebe5c99ccbc793dd37ca6872ba433848a/research/moore57-balanced-half-fibers-at-least-thirty-mixed.md). At any vertex of a hypothetical degree-57 Moore graph, choose an arbitrary 28|28 split in each of its 57 second-shell branches. A matching is clean if it preserves or swaps the two halves wholesale. **If exactly 30 matchings are mixed, then exactly 30 branches are affected.** We eliminate the 29- and 57-affected profiles here, using the independent exclusion of 15 and 20 in the source linked below. The 30-affected cycle profile and the existence question remain open.

Let F denote the simple graph of mixed branch pairs. Use the compression A and leakage Gram G from the source: A is a rational symmetric 57-by-57 matrix, A_ii=0, and A_ij=±1 exactly on clean pairs. If B is the leaf adjacency on the sum-zero spaces and L is its leakage from the chosen sign lines into their orthogonal complement, then
```
G=L^T L=56I−A−A².
```
In particular A commutes with G. G does not couple different components of F, since different source columns of L have overlapping support only if they share a mixed neighbor.

## Combinatorial equality at a mixed star

Write t for the number of nonisolated vertices of F. The [clean-star bound](https://github.com/eliottcassidy2000/math/blob/bf9f7c51663c0c8faa7ff72e69d99ac1a5927e7c/research/moore57-approximate-block-systems-29-broken-matchings.md) gives d(t−1)≥56 at each nonisolated star of degree d. With 30 edges the only possibilities for t are 15,20,29,30,57 (test t times the ceiling of 56/(t−1) against 60, also requiring that ceiling ≤t−1).

If a star saturates d(t−1)=56 and has at least one clean branch elsewhere, its neighbors are pairwise nonadjacent twins in F. Here is why the old equality argument extends beyond degree two. Apply that argument at the star to a vector whose adjoint leakage along every mixed branch is nonzero (avoid a finite union of proper kernels). In its squared-norm lower bound, equality requires equal norms for all d resulting vectors and saturation of the bound on every pairwise cross term, since the total lower bound is zero. For any two neighbors k,l, the cross operator equals minus the sum of the t−1 omitted routes (including the direct route). Attaining the norm bound in its inner product requires every omitted route to carry the marked sign line at k onto the marked sign line at l. Direct transport then says k,l are clean. If an intervening branch had just one of its pairwise matchings to k,l mixed, its two-step route could not preserve the marked line. Therefore the neighborhoods of k,l are equal, including their common star center.

At t=15 the mixed graph is regular of degree four and every star saturates. Its components would be K_(4,4), which cannot cover 15 vertices. The [independent profile calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/5cfee94e47af95c2365d3e6e9777bf9b6dc0f262/abstract-concepts/moore57-balanced-half-fibers-exclude-both-29-profiles.md) rules out t=20 by a separate local argument. The numerical bound has slack at t=30; the twin argument does not apply to those cycles. At t=29 the degree sum has excess two above degree two. A lone degree-four vertex is impossible: each of its degree-two neighbors would force it to have another degree-four twin. Two degree-three vertices cannot be adjacent, since a degree-two neighbor would force them to be nonadjacent twins. Thus they are the two shores of size two in a K_(2,3) component with three common degree-two neighbors. All remaining components are squares. This is the only remaining support at t=29.

## Six squares cannot be repaired by the K_(2,3) block

Choose a clean reference branch i0 and normalize all marked sign vectors by its direct transports. At each degree-two vertex j the clean-branch equation gives L_jk=−L_jl in the two marked input bases; thus the sum of the two transported sign words is a constant times the marked word at j. That constant must be zero: otherwise it is ±2 and both matchings would be clean. So the two correlations are opposite. Their absolute value a is consequently common around each square, with a=s/14 for an integer 0≤s≤13. Write ℓ=1−a²>0.

The antipodal pairs on a square have A_kl=−1, not just |A_kl|=1. To see the sign, in the saturated star argument the chosen leakage directions on k,l are opposite scalars times the reference-normalized words, while the 28 clean routes preserve the normalized words up to their common chosen scalar constraint. More explicitly the clean routes carry each word at k to the same word at l, using the clean-column equation and L_jk=−L_jl. Their sum is +28 on that normalized line. The remaining 28 routes must give −28, and the direct route is among them. Hence each unit antipodal difference vector has quadratic value +1 under A.

On each square the Gram blocks on the two antipodal pairs are 2ℓ[[1,−1],[-1,1]]. Its entire positive Gram space is the two antipodal differences, with eigenvalue λ=4ℓ. For each such λ the full λ-eigenspace of G is rational and A-invariant; the polynomial for A there is x²+x−(56−λ). It is irreducible over Q, because its discriminant is
```
225−16ℓ = (10241+4 s²)/49.
```
In the given range only 103² could be a square of that numerator congruent to 1 mod 4, and that would need s²=92. Thus the trace on each such eigenspace is minus half its dimension. Sum over all the different λ contributed by the six squares. The twelve difference vectors contribute +12 to this trace. Any other contribution is supported on the five K_(2,3) vertices. For any projection supported there, the absolute trace contribution is at most sqrt(5) times the Frobenius norm of the principal A block, hence at most sqrt(5·20)=10 (diagonal zero and entries at most one). The trace is positive, contradicting the irreducible polynomial.

## No clean branches also gives a contradiction at 30

Now t=57. The sum of the excess degrees above one is 3. In a connected component with v≥3 vertices it is at least v−2, and v≤3(v−2). Thus at most nine vertices are outside isolated mixed-edge components. On the at least 48 remaining vertices G is diagonal, and all its diagonal entries there equal a common g>0: compare AG=GA between vertices in different isolated-edge components, where A_ij=±1, and then use a third component to cover endpoints of the same isolated edge.

For any isolated edge g=1−(s/14)² with 0≤s≤13. The g-space of G is rational and contains the at least 48 named coordinate vectors. On it A has the irreducible polynomial x²+x−(56−g): its discriminant numerator over 49 is 10829+s², strictly between 104² and 105². Its trace must be ≤−24. But the outside coordinate vectors contribute zero to the trace, since A_ii=0. On the remaining k≤9 vertices the trace on any rank-r projection is bounded by sqrt(r(k−r)(k−1))≤sqrt(160), using Cauchy–Schwarz after subtracting (r/k)I from the projection (the principal block is traceless). This cannot supply the required negative trace.

The source excludes fewer than 30. At exactly 30, only the 30-affected cycle profile remains. The 29- and 57-affected exclusions above do not apply to more mixed matchings, general equal-block partitions, or arbitrary degree-57 graphs.
