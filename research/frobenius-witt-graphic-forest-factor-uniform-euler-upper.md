# Graphic Witt zonotopes and a height-independent upper bound for the residual Euler product

Apply the [sharp critical primitive estimate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/298568671d14b87d91ee6a623490d53495c464db/sources/frobenius-witt-critical-threshold-boundary-sum.md) to [Euler's normalized product](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9eda9f20a45a95d50d244b5e30fb4d9151822836/sources/frobenius-witt-projective-normalized-euler-product.md). Two conclusions: the polynomial factor is exactly a weighted unrooted forest count; the normalized residual product is bounded above independently of the rational node height, for each fixed jet count. There is no uniform local lower bound of this type.

## A graphic formula for the projected lattice count

Choose a depth-first leaf order, cyclically ordered. In the quotient Z^g/Z·1 send a class x to the cyclic differences (x_i−x_(i−1)). This identifies that quotient with the lattice of integer vectors of sum zero. The generator 1_C of any consecutive proper clade maps to e_a−e_b at its first boundary a and the boundary b immediately after it. The whole-bank generator maps to zero. Construct a multigraph on the g boundaries, adding a chord for every clade of size divisible by three and positive length l_C. Ignore loops. Then the projected clade zonotope, after an integral translation, is exactly the graphic zonotope of these chords of lengths l_C. In particular its lattice count is
```
P_G(l)=sum_(F unrooted forest in G) prod_(e∈F) l_e.
```
Parallel chords count as distinct edges (cannot both be in a forest). The forest formula follows by deletion–contraction: adding a segment of integer length l in a primitive edge direction adds exactly l lattice points per lattice fiber of the projection to the quotient by the edge. Each original fiber is a nonempty compact interval; increasing its upper endpoint by l adds exactly l integer positions, even if it originally contained none. Quotient by e_a−e_b contracts the two endpoints with the integral sum-zero lattice preserved. A loop adds nothing. This matches the forest recurrence and starts from one for an empty graph. Clades are laminar, so the chords can be drawn without crossings in boundary order. Before the critical projection the same argument uses g+1 line boundaries instead of cyclic differences.

For k disjoint triple children partitioning the entire bank, their boundary chords form a cycle (two parallel edges for k=2). The factor is prod_i(1+c_i)−prod_i c_i. For three triple children it is 1+c_1+c_2+c_3+c_1c_2+c_1c_3+c_2c_3. The missing top term is precisely the dependence under shared depth.

## Normalized exponent is never positive, and the polynomial factor is absorbed

Let g=3d/2>=6, and beta=2(d−1)/(g−1). At a finite place, take an integral projective chart for the named nodes, with clade lengths l_C and h=|C|. The local normalized bad-place ratio U_p is the primitive critical slope times |Delta|^beta divided by K_d(q). Euler's projected sharp estimate and the marginal exponent give, up to multiplicative constants depending only on g,
```
U_p is comparable to P_G(l) q^(−sum_C gamma(h_C) l_C),
gamma(h) = beta binom(h,2) − E_h
         = [h(g−h)/(g−1) − 1_(3 does not divide h)]/3.
```
The constants can indeed be chosen independent of q>=2: in the projected-distance argument the normals are fixed by g, and all geometric loss sums are bounded by their q=2 sums; the primitive survival factor has uniform positive lower bound; K_d(q) lies between 1−q^(−3d) and (1+q^−1+q^−2)^g. The exponent identity follows by inserting E_h=(2h²/3)−h+1_(3 does not divide h)/3.

Here gamma is zero at h=g,g−1 (and the irrelevant singleton h=1) and strictly positive on 2<=h<=g−2. Every nonloop forest generator lies in this strictly charged range: g−1 is not a multiple of three, and g maps to a loop. Put gamma_*=min_[2,g−2] gamma>0. Since P_G<=prod_e(1+l_e), the exponential absorbs the forest factor. For all sufficiently large q depending only on g, use (1+l)<=2^l<=q^(gamma_* l/2) for every nonnegative integer l. Whenever at least one charged clade has positive length, U_p is then at most C_g q^(−gamma_*/2), hence at most one beyond a fixed cutoff. For each of the finitely many smaller rational primes, exponential decay similarly bounds U_p over *all* lengths, since only a fixed number of clades can occur.

If no charged clade has positive length, after removing common depth there is either total residue separation, or one cluster of g−1 nodes and one singleton. In the second case let a be a node in the large cluster and b the isolated node, and let c be the internal common depth. The coordinate (z−a)/(pi^c(z−b)) separates the large cluster modulo pi and sends b to infinity; the other residual points are distinct in the projective line. If q>=g there is an unmarked residual point, and an integral projective change moving that point to infinity yields an affine residue-separated chart. By local projective invariance U_p=1. Thus every sufficiently large rational prime has U_p<=1 in **every** configuration. Over Q the finite residual factor has an upper bound depending only on d, from the finitely many small primes. At d=2 the residual factor is already identically one. This improves the earlier [polynomial homogeneous-height upper bound](https://github.com/eliottcassidy2000/math/blob/68df836df221a83329564c1792b2587a55949e40/research/frobenius-witt-residual-euler-product-homogeneous-height-bound.md) for this specific normalized split invariant. The single-pair examples still give U_p tending to zero.

## Archive transfers

* [Erdős–Straus spanning-forest ledger](https://github.com/eliottcassidy2000/math/commit/be02b40cb52fdac480cc058ba9a3626d61ee5779): price independent constraint sets by forests; here deletion–contraction computes the count exactly.
* [Noncrossing Clebsch pair queries](https://github.com/eliottcassidy2000/math/commit/a04cfdf5c821faa25fe8286244e7fd6cf6e30ba7): the endpoints are physical named chords, not independent aggregate counts; cyclic difference makes them canonical up to the leaf order.
* [Noncrossing-list endpoint cancellation](https://github.com/eliottcassidy2000/math/commit/773e108757bdb6fa5c1dbb0b72210ec6af607325): the shared-depth quotient is precisely the cancellation at the two boundary endpoints, and reduces the dimension when the corresponding chords cycle.

The uniform bound is for the normalized critical split-Witt product. It does not construct general arithmetic shtuka gluing, supply an archimedean cohomology, or furnish a Diophantine height inequality.
