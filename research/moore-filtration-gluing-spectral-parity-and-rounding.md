# Moore graphs price the error in gluing two-jump filtration laws

Continue [Heraclitus's source-level gluing obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/baa95328a4c641565856ae8bcff8c132e9195df8/sources/heraclitus-project-zeros-pairwise-filtration-law-gluing-obstruction.md). Assign distinct rational lines in one rational plane to the vertices of G. Every requested edge law wants fair opposite signs; a joint law with fair marginals has total-variation error P(same sign) at each edge. Complement symmetrization always makes a distribution on cuts have fair marginals. Let ε(G) be the minimum over cut distributions of the worst-edge error.

## Sharp existing cases and conditional degree 57

| comparison graph | optimal / conditional error |
|---|---:|
| 5-cycle | 1/5 |
| Petersen | 1/5 |
| Hoffman–Singleton | 2/7 |
| hypothetical degree-57 Moore graph | 531/1235 ≤ ε(G) ≤ 1/2−arcsin(8/57)/π |

Thus the Petersen pentagon threshold does not survive increased overlap: even though the Hoffman–Singleton graph also has girth five, its local five-cycle price 1/5 is strictly too low. All bounds in the last row are statements conditional on graph existence.

## The spectral lower bound with an integral parity refinement

For n vertices of degree k and least adjacency eigenvalue −s, put B=A+sI. For x∈{−1,1}^n with cut size c, xᵀBx=n(k+s)−4c. Positivity gives c≤n(k+s)/4. If k+s is odd and s is integral, each coordinate of Bx is odd, while 0≤B≤(k+s)I. Hence
```
n ≤ ||Bx||² ≤ (k+s) xᵀBx,
c ≤ n[(k+s)−1/(k+s)]/4.
```
The second inequality has equality only if Bx lives in the top eigenspace of B. For a connected graph this makes Bx constant, and equality in the first inequality forces Bx≡+1 or −1. For a Moore graph of degree k and diameter two, n=k²+1 and A²+A−(k−1)I=J; this follows by counting common neighbors. In the degree-57 case the eigenvalues on the orthogonal complement of constants are 7 and −8. The parity-refined cap is exactly 52800, out of 92625 edges, giving the error lower bound 39825/92625=531/1235. By comparison the real spectral bound before the odd-integer step is 52812.5. For cut equality, orient x so Bx=1; its sum is 50, giving shores 1650 and 1600 with cross degrees 32 and 33, respectively. This is the [perfect coloring](moore57-perfect-coloring-hexagon-ledger-and-sixth-return.md) already studied in the archive, now forced by tightness of this gluing bound.

The Petersen graph (k=3,s=2) also satisfies the odd-integer hypothesis, so its cuts have size at most 12. In the Kneser description, the four 2-subsets containing a given element are independent, producing a cut of size 12. Permuting the five ground labels acts transitively on edges, so a uniform orbit of that cut attains error 1/5 everywhere. For the Hoffman–Singleton graph (k=7,s=3), the ordinary bound is 125. In [Hafner's point–line presentation](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/JACO/Volume18_1/np3862514r41w675.fulltext.pdf), the two shores of 25 each have degree 5 across (all affine incidences) and degree 2 within (five pentagons each). This attains 125 of 175 edges, and averaging over its [edge-transitive action](https://cfc.nankai.edu.cn/_upload/article/files/94/42/d0dd39cc4d2badcbf4beb5bf2442/4338cbb6-a74f-4198-b24e-e86dde71741b.pdf#page=10) gives the exact 2/7. On C5 rotate a cut missing one edge.

## A candidate joint law must be balanced more strongly than an average cut

If the degree-57 lower bound were attained, all supported cuts would have size 52800, and all edges would have the same error. Orient each cut with its larger shore positive, so (A+8I)x=1. If γ is the common expected edge product, then
```
57γ = E[x_v (Ax)_v] = E[x_v]−8.
```
Consequently every vertex belongs to the larger shore with probability 33/65. At first and second moment level this has no PSD obstruction: let P be the projector onto the −8 eigenspace with diagonal a, μ=1/65, and set M=μ²J+(1−μ²)P/a. Then M−μ²J is PSD, diagonal(M)=1, all edge products are (μ−8)/57, and the affine constraint holds in the moments. All two-sign probabilities are nonnegative: explicitly the edge entry is (μ−8)/57, the nonedge entry of P is positive by the formula below, and all entries are at most 1. This covariance is not a construction of a distribution on perfect colorings.

## Explicit upper bound without edge transitivity

For a diameter-two Moore graph with nontrivial eigenvalues r and −s, the projector onto the −s eigenspace is
```
P = (r I − A + (k−r)J/n)/(r+s).
```
Its diagonal is constant, as is its edge entry. Since AP=−sP, the edge entry divided by the diagonal is −s/k. Use the rows of P, normalized to unit length, as vertex vectors and cut by a uniformly random hyperplane through the origin. Each edge has equal-vector sign probability 1/2−arcsin(s/k)/π, by the planar angle between its two vertex vectors. This applies to the hypothetical graph with k=57,s=8, and needs no assumed automorphisms or perfect colorings. Numerically the bracket is [0.4299595,0.4551770].

This is a quantitative obstruction to coupling a particular collection of comparisons, not to the pairwise Lean law and not to existence of the graph. See the original [Hoffman–Singleton Moore analysis](https://paperzz.com/doc/7615948/on-moore-graphs-with-diameters-2-and-3) for historical context. Archive prompts from elsewhere: [Golay–Bott octad carriers and choice-free Collatz precision](https://github.com/eliottcassidy2000/math/commit/ae2cded28823cd9cf7af2b28f0e3f1cd373eb884), [Pell-separated twin-triangle windows](https://github.com/eliottcassidy2000/math/commit/d85ab97d08f86b4c85351f5dfd9cce938c984d8a), and [tournament spectral purification](https://github.com/eliottcassidy2000/math/commit/c85035fd0bf149aa719f29738871494d7ba2d302). They suggest keeping the exact integral mark alongside the averaged spectral test.
