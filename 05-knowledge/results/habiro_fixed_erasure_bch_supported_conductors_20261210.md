# BCH checks give nearly optimal conductor budgets at every fixed erasure depth

Extend [the sharp two-erasure conductor allocation](https://github.com/eliottcassidy2000/math/commit/1bc86ab718ba2934eb1d039fab3179cbace0e10e). Let r be the number of inertia axes and D=binom(r,2). Fix u≥1. For all sufficiently large r, there is a supported conductor coefficient board of rank D with:

* all positive sites, distance at least 2u+2, and at most D+um+1 sites;
* exactly two negative sites on distinct axes, distance at least 2u+1, and at most D+um sites,

where m is the smallest integer with 2^m−1≥D+um+1. Distance is the minimum nonzero Hamming weight of a combination of coefficient columns. Thus the respective boards tolerate any 2u+1 or 2u erasures. Both redundancies are within O_u(1) of the unrestricted binary coding lower bound. This is a result about coefficient readings, not the geometric Habiro square.

## Checks with no short zero sums

On F_(2^m) use the labels
\[
                           H(x)=(x,x^3,\ldots,x^{2u-1}).
\]
Take nonzero x in the mixed case, and use (1,H(x)) on all x in the positive case. Any zero sum among at most 2u distinct nonzero x would give vanishing power sums through the 2u-th by repeated squaring, since the odd parts of these exponents are at most 2u−1. For q selected elements, the q equations with powers 1 through q are an invertible Vandermonde system times the nonzero diagonal of the x's, impossible for all coefficients one. For the positive labels a zero sum must also have even cardinality; if zero is one of the selected x, omit it before the same Vandermonde argument. This proves the required distances for any subset of the labels.

To preserve even or odd column parity, use auxiliary labels G(x)=(1,H(x)) in either case. Work in the actual span of G in the full label pool, of dimension h≤um+1. In the mixed case its dimension is one larger than that of the H-labels. Indeed if the constant function one on nonzero x were a linear combination of their coordinates, it would be the indicator x≠0 on the full binary cube, since all those coordinates vanish at zero. That indicator has Boolean degree m, while the coordinates of H have degree bounded by d0=max_j wt₂(2j−1), fixed as m grows. To see the upper bound, each field power is a product of as many F₂-linear Frobenius powers as its binary weight.

## Make every bundle see the same checks

Any nonzero binary linear form on the actual auxiliary span evaluates to a nonzero Boolean function on the label pool of degree at most d0. A nonzero Boolean function of degree ≤d0 on m bits has support at least 2^(m−d0), by induction on one coordinate: if the opposite slices differ, their difference has one smaller degree and at least that many inputs with one surviving slice; if they agree, double the support in m−1 variables. On nonzero inputs only, at most one point is lost. Thus a fixed nonzero functional is nonzero on at least a constant c_u>0 fraction of the pool, for all sufficiently large m.

Set N=D+h in the positive case and N=D+h−1 in the mixed case. Sample N distinct labels from the pool and split them into balanced bundles of sizes m_i. The probability that any bundle misses a functional is at most r(2^h−1)(1−c_u)^(min m_i), by sampling without replacement and a union bound. It is less than one for large r, because h=O_u(log r) but min m_i grows linearly in r. Choose a split for which all bundle maps onto the auxiliary check space are surjective.

## Recover the required support, not just an unrestricted code

For each even axis-pair color ij, let W_ij be the zero-auxiliary-syndrome vectors supported on the two bundles. On a connected color component S, the sum of these spaces has dimension Σ m_i−h: clear matching syndromes along a spanning tree using bundle surjectivity, then clear within the individual kernels. For a proper S with j≥2 we have Σm_i≥binom(j,2)+h for large r. For 2≤j≤r−2, use m_i≥(r−2)/2 and the minimum of the resulting concave slack at an endpoint. For j=r−1, use N−h≥D−1 and max m_i≤r−2. For the full set N−h is D in the positive case and D−1 in the mixed case, exactly the number of even colors. Thus the independent transversal criterion, as used in the older proof, supplies one independent vector in every even color.

In the mixed case reserve one color between two designated negative sites. Pick any vector on that color's two bundles with H-syndrome zero and auxiliary parity one. Such a vector exists by auxiliary surjectivity; its odd parity makes it independent of the even choices. Each column is then arithmetically realized by the signed Legendre construction, and the full board is contained in the original H-check code (or the extended code for the positive construction). The exact check dimensions are h and h−1 respectively.

## Redundancy

Disjoint radius-u error balls around the 2^D words of a binary code of minimum distance at least 2u+1 imply N−D≥log₂(Σ_(j=0)^u binom(N,j))=u log₂ D−log₂(u!)+o(1) for these asymptotic budgets. Here m=log₂ D+O(1), so the displayed construction attains the leading term with an additive O_u(1) gap.

For u=2 one may take r≥256 explicitly. With k=ceil(log₂ r), m≤2k and h≤4k+1, and each nonzero functional hits at least 6/25 of the pool (degree ≤2, with at most one lost point). Hence the union bound is at most \(2^{5k+1-(3/8)\lfloor(r-1)/2\rfloor}<1\) for r≥256. The proper-subset rank inequalities above also hold there. This gives four-erasure mixed boards and five-erasure positive boards at near-optimal logarithmic redundancy, without assuming that an arbitrary BCH generator already respects two-bundle support.

## The construction also covers a growing erasure depth

For sufficiently large r it works uniformly for \(1\le u\le \sqrt{r/\log r}/20\) (natural log here). Indeed \(m\le2\lceil\log_2 r\rceil\) and \(2^{d_0}<4u\), so even omitting x=0 leaves each nonzero check functional supported on at least a \(1/(8u)\) fraction of the label pool. The logarithm of the bad split bound is then at most \(5u\log r-r/(24u)<0\), using \(\min m_i\ge r/3\). In this range \(h=O(u\log r)=o(r)\), so all proper-subset rank tests still hold. This gives erasure depth of order \(\sqrt{r/\log r}\) using \(O(u\log r)\) extra sites; the additive-constant optimality claim above is only for each fixed u.
