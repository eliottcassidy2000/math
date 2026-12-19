# Middle-dimensional address views force linear scalar covariance error

**Conditional source obstruction on the specified pair tests, and exact ordinary Gaussian repair.** [Euler's one-bit calculation](https://github.com/eliottcassidy2000/math/blob/e5b256dbb1bb87596518375e8361a91ac76296b5/research/absolute-shtuka-projective-xor-covariance-repair.md) keeps single-bit linear views. Instead take **all k-dimensional linear views of a 2k-bit address**. In units of log 2, keep all variances and every covariance with the full address fixed. The exact smallest maximum error in covariances between views, even when demanding the ordinary target dim(U intersect V) for *all* pairs, is
```
delta_k = (k/2)(1-2^(-k)).
```
Thus at fixed address comparisons the normalized absolute error is asymptotic to one quarter of the full address variance. This is about scalar pair repair, not arithmetic gluing or existence of the stipulated source object.

## Lower bound from a marked spread

Let V=F_2^(2k), and identify it with F_(2^k)^2. The q+1 slope lines (q=2^k), including the vertical line, are k-dimensional F_2-subspaces. They intersect pairwise trivially, and partition the nonzero vectors. Mark each separately. A linear coordinate relabeling makes any pair disjoint-support paths; by the same disjoint-support and renaming tests as in the [pinned XOR proof](https://github.com/eliottcassidy2000/math/blob/63e1fa770d7062b4d54f9fed872804851c99e2d8/research/absolute-shtuka-source-xor-core-forbids-common-scalar-law.md), the source pair target is zero. Each view is comparable with the full address, so the nested test fixes covariance k, with variances k and 2k.

If the covariances between these m=q+1 views are all at most delta in absolute value, their sum S has variance at most m k+m(m−1)delta. Its covariance with the address is mk. Cauchy–Schwarz implies delta≥ (k/2)(1−1/(m−1)). This lower bound only uses disjoint and nested pair tests. It does not assume that the pinned source supplies the intersection-dimension rule for an arbitrary partially overlapping pair.

## Centered named-point incidence attains the bound on the entire middle layer

Set M=q²−1 and s=q−1. For each k-subspace U take its indicator vector on the M **named nonzero points** and subtract its mean s/M. Divide by sqrt(s−s²/M), giving a unit vector z_U. Take an independent standard Gaussian G on that point-coordinate space and a scalar standard Gaussian Z. Define the full address A=sqrt(2k) Z and the view score
```
Y_U = sqrt(k/2) (Z + <G,z_U>).
```
All variances and address covariances are fixed as required. For h=dim(U intersect V), its pair covariance is
```
K(h)=delta_k +(k/2)(2^h−1)/(s−s²/M).
```
At h=0 this is delta_k, and at h=k it equals k. The convex function K(h)−h lies below the larger endpoint delta_k. For distinct views h≤k−1, so h−K(h)≤k−1−delta_k≤delta_k, using k≤2^k. For identical views the error is zero. This proves optimality simultaneously on all middle-dimensional views, not only a spread. On a spread the centered indicators sum to zero exactly, which is why the address Cauchy–Schwarz bound is saturated.

## All ranks at once: sharp asymptotic with the address fixed

For the stronger ordinary intersection target on the whole subspace lattice of rank r, take A=sqrt(r) Z and, for each proper nonzero U of dimension a, let
```
Y_U = (a/sqrt(r)) Z + sqrt(a−a²/r) Z_U,
```
with all Z_U independent of each other and of Z; take the zero view to be 0. For a distinct pair of dimensions a,b the covariance is ab/r. If a≤b, the target lies between max(0,a+b−r) and a. The errors at those endpoints are each at most r/4: the upper endpoint gives a(r−b)/r, and the lower gives either ab/r when a+b≤r, or (r−a)(r−b)/r otherwise. This preserves all address comparisons. Restricting to a 2 floor(r/2)-dimensional marked coordinate subspace gives the middle-layer lower coefficient asymptotically: with ambient variance r and covariances k=floor(r/2), Cauchy gives k²/r−(k−k²/r)/(2^k). So the fixed-address minimax on the stronger entire-lattice target is r/4+O(1), with exact middle-layer value above for even r.

The [marked subspace lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) matters here: the repair uses the incidence on named points, not only the dimensions of views. The formula approximates Gaussian covariances. It does not provide a common rank law on the arithmetic overlap core.
