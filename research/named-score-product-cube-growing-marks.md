# A growing product-uniform window for named lattice scores

**Proved.** For every fixed positive integer q, let k named score coordinates be observed in the uniform lattice-score law on P_n(q), or in its uniform relative-interior law. For 1≤k≤n/4 their total-variation distance from the product of the corresponding full discrete uniform intervals is
```
O_q(min(1, (k+1) sqrt(k/n))).
```
In particular k=o(n^(1/3)) is allowed. This is a sufficient window, not a sharp transition. At q=1 the interior assertion applies to uniform strong scores, not uniform strong tournament orientations.

The [fixed-mark contraction proof](https://github.com/eliottcassidy2000/math/commit/2e8c2aa2cc5307c0486eeebe5ec5a7fdb985899d) gives an exact mixture over forests away from the k marks. If g is the largest remaining component, the contracted star supplies a central cube and misses an O_q((n−g)/n) fraction of each coordinate interval. This bounds conditional total variation by O_q(min(1,k(n−g+1)/n)). We sharpen the tail of n−g rather than using only the mean distance to the deleted marks.

## Exact fragment intensity for a deleted set in a Cayley tree

Take a uniform labeled tree on b sites; delete h fixed sites, 1≤h<b. Let N_j be the number of surviving tree components of order j. Then
```
E N_j = h/[j(1−j/b)] · Pr(Bin(b−h,j/b)=j),  1≤j≤b−h.
```
Choose a candidate subset A of j undeleted vertices. It is a component precisely when its induced tree is connected and all tree edges out of it meet deleted sites. Its induced tree has j^(j−2) choices. Contract it to a single node, keeping j parallel edges to each deleted site and no edges to any other site. The other b−j nodes form a complete graph. Delete the contracted row/column in the matrix-tree determinant. With m=b−j, the remaining matrix has diagonal part m+j on the h deleted sites, m on the other sites, minus the all-ones matrix. Its determinant is
```
(m+j)^h m^(m−h) [1−h/(m+j)−(m−h)/m]
    = h j b^(h−1) (b−j)^(b−j−h−1).
```
Divide the product by b^(b−2) and sum over binomial(b−h,j) choices. The formula follows. Independent Prüfer enumeration checked all 54,738 trees counted across the 14 choices b=3,…,7 and h≤3, h<b.

When h≤b/2 and j≤b/2, the binomial point probability is O(j^(-1/2)) (its variance is at least j/4, and the maximum point mass has the square-root bound by Stirling). Thus E N_j≤C h j^(-3/2). The expected number of components of size in (t,b/2] is at most C h/√t, and the expected total mass in components of size ≤t is at most C h√t. At most one component exceeds b/2. Hence the probability that the surviving mass outside its largest component exceeds t is at most C h/√t: either a medium component occurs or the small components contribute more than t. This also covers the case where no component exceeds b/2. With h=0 the outside mass is zero.

## From full forest to score cube

For the closed score mixture the unmarked forest is the restriction of a full q-weighted forest. If its original largest tree has b sites, then E(n−b)=O_q(1): the expected total mass in components of size j≤n/2 is summed as
```
Σ_(j≤n/2) j a_j L*_(n−j)/L*_n = O_q(Σ_j j a_j) = O_q(1),
```
where a_j∼c_q j^(-5/2) is the tilted tree coefficient and L*_n the correspondingly tilted assembly coefficient from the [score forest law](https://github.com/eliottcassidy2000/each-problem/commit/c25e30333790d96413555ef0d648ea622fe36f3b). The ratio is uniformly bounded in this range by regular variation, and that mass bounds n−b even when there is no tree larger than n/2.

Conditional on the giant label set, its tree is Cayley uniform and the number h of marked deletions inside it is at most k. On b≥n/2 we have h≤b/2. Combining the fragment bound with Markov for n−b gives Pr(n−g+1>t)=O_q((k+1)/√t), including t≤O(k) by the trivial bound. This implies
```
E min(1,k(n−g+1)/n)
 = (k/n) ∫_0^(n/k) Pr(n−g+1>t) dt
 = O_q((k+1) sqrt(k/n)).
```
The interior mixing law has Radon–Nikodym derivative with respect to the closed mixing law bounded by the reciprocal total interior fraction, which tends to e^(1/q). The same bound therefore holds there. This proves the score theorem and keeps the growing number of marks separate from the exact sum constraint on all coordinates.

Archive lenses: the [multipartite tree rooted-degree law](https://github.com/eliottcassidy2000/math/blob/e74c6ba37c32c91ff74c333b53326485c3676962/research/littlewood-sharp-pairwise-forest-multipartite-tree-root-degree-law.md) keeps the actual root choices in a matrix-tree calculation; the [rooted/unrooted tree-sector split](https://github.com/eliottcassidy2000/math/blob/e74c6ba37c32c91ff74c333b53326485c3676962/research/erdos-a000568-tree-sector-two-endpoint-center-recursions.md) distinguishes a rooted branch test from its whole-tree generating law; the [clique-deletion sketch](https://github.com/eliottcassidy2000/math/blob/e74c6ba37c32c91ff74c333b53326485c3676962/03-artifacts/drafts/interlacing-clique-deletion.md) is a separate reminder that deleting physical names and resampling the surviving quotient need not have the same law. No interlacing claim is used.
