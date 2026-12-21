# A weight-76 Moore residue needs at least twenty new sites modulo nine

Conditional on a degree-57 Moore graph and the existence of a weight-76 kernel word from [Lagrange's equality theorem](https://github.com/eliottcassidy2000/math/blob/ac5b19ea0da6fc6f6c85122d917279b68651bb8a/research/lagrange-moore-odd-prime-eigenleg-support-76-77.md). The two shores P,Q have size 38 and each induces a matching. Outside them the cross sites X are indexed by the pairs in P×Q and have exactly those two support neighbors; T+ and T− have 228 sites each, the homogeneous triples of their respective shores; U has no support neighbors.

Normalize the residue to w=1_P−1_Q and put t=1_T+−1_T−. Then (A+8I)w=9w+3t. Therefore any mod-nine lift is w+3z with
```
(A+8I)z = −t (mod 3).
```
At least **20 coordinates of z outside P and Q must be nonzero**. In particular the weight mod nine of any such lift is at least 96. This neither constructs the equality word nor claims an arbitrary mod-nine word must reduce to one.

## Two local budgets

Write x,a,b for the numbers of X,T+,T− neighbors of a site v outside the shores. Unique common neighbors give
```
class of v    x+3a    x+3b
X               36      36
T+              32      38
T−              38      32
U               38      38
```
For X, the two direct shore contacts each pay for their own matched mate, leaving 36 on either side to reach via the indicated outside neighbors. For T+, its three direct P contacts pay for three matched mates, so 32 remain; on Q all 38 remain. The other cases follow by exchanging shores or having no direct contact. These counts include each remaining target exactly once by the Moore property.

A new correction site contributes to at most 24 triple rows of the lift equation: X and U have a=b≤12; a T site has a+b≤22 plus its own diagonal contribution. Also the X rows touched by one correction site form a matching in the 38×38 cross grid. Two X neighbors sharing a shore endpoint give a four-cycle, and an X site itself can be included in this matching because an adjacent X site sharing an endpoint would give a triangle. At X a correction site touches at most 37 cross rows counting its diagonal, at a triple at most 32, and at U at most 38.

## Connected clean grid

Remove all X rows touched by the new correction sites and interpret the remainder as a bipartite graph on the old shores. Every retained row gives z_p+z_q=0. If this graph is connected, z is constant on P and its opposite on Q. The old correction coordinates then sum to zero on every triple. All 456 triple rows must be touched by new sites. Fewer than 19 sites cannot touch them in view of the 24-row bound. With exactly 19 they must cover those rows without overlaps, each hitting exactly 24; such a site is necessarily X or U and hits twelve of each sign. Its single nonzero residue would have to cancel both opposite right-hand sides using coefficient one on both kinds of rows. Impossible.

## Disconnected clean grid

With at most 19 new sites, the clean cross grid has minimum degree at least 19. Disconnection is possible only with exactly 19 sites and two components K_(19,19), since each component must contain at least 19 points on each shore. The removed rows then total 722=19·38. Every new site must touch the full 38 cross rows without overlaps. Only U can do so, and the table implies it then hits no triple rows.

Write c,d for the two constants on the two P groups. A P triple meeting the first group in k vertices has correction sum k(c−d) mod 3. All 228 P triples would need that sum to be −1, so c≠d and k is the same, either 1 or 2, for every triple. But each of the 19 points in the first group lies on exactly 18 triples: its 36 unmatched same-shore partners arrive in pairs. Thus the total is 342, not 228 or 456. This excludes the disconnected case and proves the bound.

The mixed cross-grid rows and both signs of the triple rows are essential. Counting the two residue shores separately misses the 19-site obstruction.
