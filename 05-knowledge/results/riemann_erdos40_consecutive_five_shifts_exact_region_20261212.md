# The five consecutive shifts already give a nonconvex overlap region

2026-12-12 · **PROVED**, ordered sum cap 4 or 5. No computation is needed for the theorem.

For the measured bank \(\{1,2,3,4,5\}\), write \(x_i\) for retention at shift \(i\), and project to
\[
 y=x_1,\qquad z=x_2+x_3+x_4-x_5.
\]
The exact projected region is \(0\le y\le 1/2,\ \ell(y)\le z\le u(y)\), where
\[
\begin{split}
 \ell(y)&=\max\{y/2-1/2,\ 2y-1\},\\
 u(y)&=\begin{cases}
 3/4-y/4 &0\le y\le1/7,\\
 2/3+y/3 &1/7\le y\le1/4,\\
 1-y &1/4\le y\le1/3,\\
 2-4y &1/3\le y\le1/2.
 \end{cases}
\end{split}
\]
In particular the possible readings \((0,3/4)\) and \((1/4,3/4)\) have an impossible midpoint: the roof at \(y=1/8\) is \(23/32\). The deepest deficit from the convex hull is \(1/28\) at \(y=1/7\); the missing triangular area is \(1/224\). This is the smallest possible maximum shift of a nonconvex bank, since five distinct positive shifts need maximum at least five and [at most four shifts are always convex](https://github.com/eliottcassidy2000/math/commit/568adce624303651d9bbbf60c5199ec8fe8e7e7a). It replaces the widely spaced labels of [Gauss's first five-shift example](https://github.com/eliottcassidy2000/math/commit/1a686604f9fcfc1cbcea52f0203d49caf958400c), not his general method. No density result for Erdős #40 is claimed.

## The four top tiles and their conflicts

Use the [finite rooted tile atlas](kaczynski_erdos40_rooted_tile_limit_complete_classification_20261212.md): project the union of point-weighted convex hulls of compatible connected Sidon tile banks. Each shift is used at most once per tile. A tile of size \(n\) has \(x_i=1/n\) if it contains distance \(i\), and zero otherwise. Pair compatibility is equivalent to the absence of a triple with increasing gap pair \((a,b)\) in the first tile and \((b,a)\) in the second. Tiles of size at most two are automatically compatible.

The global support inequality is \(z\le3/4\). With three sites there can be at most two of distances \(2,3,4\), because none of the three distinct distances is the sum of the other two. For five or more sites \(z\le3/5\), and with at most two sites \(z\le1/2\). Thus equality requires four sites, containing distances \(2,3,4\) but not 5. The three positive-labelled edges form a tree: they cannot form a triangle.

* For a star, center at 0 and reflect so the edge of length 2 points to \(+2\). The length-3 endpoint must be \(+3\), avoiding distance 5. The length-4 endpoint must be \(-4\) since \(+4\) repeats distance 2. This gives the tile \(\{0,4,6,7\}\) or its reflection, \(\{0,1,3,7\}\). Call these High. They contain distance 1.
* For a path, orient its traversal so the three steps occur in one of the orders \(2,3,4\), \(3,2,4\), \(2,4,3\) (absolute lengths). Adjacent 2 and 3 require opposite signs, avoiding 5; adjacent 2 and 4 require the same sign, avoiding a second distance 2. In order \(2,3,4\), the 3 and 4 steps must have the same sign to avoid two distances 1, but then the full path spans 5. In order \(3,2,4\) the forced signs give a full path of distance 3, a repeat. In order \(2,4,3\), the 3 step must have the same sign as the 4 step: otherwise it gives length 3 both on its own and over the full path. The tile is \(\{0,2,6,9\}\) or \(\{0,3,7,9\}\). Call these Low. They lack distance 1.

For the High rows \(\{0,4,6,7\},\{0,1,3,7\}\) and Low columns \(\{0,3,7,9\},\{0,2,6,9\}\), the following ordered gap pairs occur in the High tile and reversed in the Low tile:
\[
 \begin{pmatrix}(4,3)&(4,2)\\(2,4)&(3,4)\end{pmatrix}.
\]
No compatible bank can contain both types.

## Exact roof, floor and filling

Every non-top tile has \(z\le2/3\). Every tile other than the High ones obeys \(z\le3/4-y/4\): when \(y=0\) this is the global bound; when \(y=1/3\) use the three-site bound; for \(y>0\) at \(n=2\) use \(z=0\), at \(n=4\) use \(z\le1/2\) (non-top), and at \(n\ge5\) use \(z\le3/n\). Every tile other than the Low ones obeys \(z\le2/3+y/3\), using the High point \((1/4,3/4)\) and the bound on non-top tiles. Taking the union over compatible banks gives the max of the two lines up to \(y=1/4\). At all \(y\), the inequalities \(z\le1-y\) and \(z\le2-4y\) follow directly from tile size: for the former at most four positive labels can contribute to \(y+z\) when \(n\ge4\), and the bounds at \(n\le3\) were checked above; for the latter \(n\ge4\) gives \(y\le1/4\), \(n=3\) gives \(y\le1/3,z\le2/3\), and \(n=2\) is immediate. These bound the upper two intervals.

Each branch is attained by a compatible pair, listed from left to right:
1. Low \(\{0,2,6,9\}\) and \(\{0,1,3\}\);
2. \(\{0,3,7\}\) and High \(\{0,1,3,7\}\);
3. High \(\{0,1,3,7\}\) and \(\{0,1,3\}\);
4. \(\{0,1,3\}\) and \(\{0,1\}\).

The triples in 2 and 3 occur directly in their High tile, which is Sidon and cannot also have their reversed triples. In 1 the reverse \((2,1)\) is absent in the Low tile. The pair in 4 cannot obstruct compatibility.

For the floor, \(z\ge-x_5\). At \(n\ge3\) we have \(x_5\le1/n\) and \(y\le1/n\), yielding \(z\ge y/2-1/2\) and \(z\ge2y-1\); at \(n\le2\) check directly. The three floor vertices are supplied by \(\{0,5\}\), \(\{0,1,6\}\), and \(\{0,1\}\). These floor tiles coexist with each of the four roof witness banks: the only three-point floor tile uses distance 5, which no listed roof tile contains. So each vertical segment follows by convex interpolation within a single compatible bank. Outside \([0,1/4]\) the roof is concave; the convex hull replaces just the first two upper branches by height \(3/4\), giving the claimed triangle.

## Dictionary and independent archive draws

* **Objects and moves.** At this supporting face, grow a connected labelled tree and orient each length when realizing it in the integer line. Reflection reverses all ordered triple gaps. Distinct realized tiles are linked by *symmetric* compatibility, not by a forced tournament edge; the missing edges between the two top types form a \(K_{2,2}\) conflict. Forgetting chirality keeps the scalar retention but can lose the obstruction. The four entries of the gap table are the decisive witness; changing cap or allowing a common reflected triple destroys the inference.
* [C13 homometric masks with pendant readout](https://github.com/eliottcassidy2000/math/commit/1473f5253256ffc6590668887a095e0d90f337a8): separate a scalar profile from a marked neighborhood readout. Here some orientations have the same profile but the local ordered gaps certify which profiles can coexist.
* [Indispensable Sidon-cycle moves](https://github.com/eliottcassidy2000/math/commit/856b287c54bff7759fcb277bf031434c73d3bd32): uniqueness of pair differences is operational, not just a count. Here it forces a three-edge tree on four sites and rules out repeating the reversed triple inside one tile.
* [Equal-weight split-conic cubic cancellations and tetrahedral seam](https://github.com/eliottcassidy2000/math/commit/2ab41871f6019ddd5dae7cb37fdd5307c2f03d2a): retain the small signed separator after aggregate cancellation. Here the negative mark at 5 deletes would-be face maximizers without measuring a large-separation bank; no cubic identity is imported.
