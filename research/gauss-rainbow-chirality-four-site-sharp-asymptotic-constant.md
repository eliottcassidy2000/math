# One extra physical site: sharp leading constants for sparse rainbow chirality banks

December 22, 2026. Exact model theorem, not a claim about a general determinant oracle. Extends [Weil's sparse site/read tradeoff](https://github.com/eliottcassidy2000/math/blob/8b4add208626ebcf9fecd13e1aafdd6d431d0e0a/research/weil-sparse-rainbow-chirality-site-read-tradeoff.md) and [Parmenides's one-copy compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/8d30e5b7d7c96642228e31ec6c9551caa63f995f/research/su2-chirality-one-copy-per-site-rainbow-bank.md).

Let p be a nonzero simple r-vector in exterior coordinates on k named sites, r fixed >=2. One read is a weighted rainbow determinant: r disjoint nonempty shores, with total at most r+1 sites, one copy each and positive rational weights. For SU(2) r=3 this is the signed residual of the three-hub compiler, not a bare log determinant. Gram trusted: distinguish p from -p. Need at least q=2E+F+1 nonzero residual reads for every simple p. Let N=binom(k,r), and B_r(k,q) be the minimum report count. Then for fixed r,q,

- q=1: ceil(2N/3) <= B_r(k,1) <= 2N/3+O_r(k^(r-1)).
- q>=2: ceil(q N/2) <= B_r(k,q) <= q N/2+O_{r,q}(k^(r-1)).

In particular the constant at four sites (r=3) is 2/3 for a clean read bank and q/2 with faults. Compare qN when only r sites may be used. Positive weights suffice. Repetition of calibrated reports is permitted. For q=1 the witness margin is at least ||p||_infinity/100 without row normalization, hence >=||p||_2/(100 sqrt(N)); q>=2 has a positive constant depending only on r,q by finite-dimensional compactness of the local banks below.

## Lower bounds

A read has one exterior coordinate (singleton shores) or two adjacent exterior coordinates (one double shore, sharing r-1 names). Regard coordinates as vertices of a multigraph, each read a loop or edge, with nonzero weights at endpoints. For q>=2 test every coordinate vector: each coordinate must occur at least q times, hence at least qN/2 reports.

For q=1, a connected component with fewer edges/loops than vertices is a tree (including an isolated vertex). Its kernel has a vector with all its coordinates nonzero, obtained by recursively taking opposite weighted ratios. A one-vertex component is already a simple vector. A two-vertex tree also has a simple kernel vector: both r-subsets share r-1 names, so both coordinates are terms of the same exterior factor. Thus every deficient component must have at least three vertices, requiring v-1 >= 2v/3 rows; other components already require v. Summation proves the lower bound. It is not enough to merely cover all coordinate triples.

## Transversal reduction

Break the named sites into consecutive blocks of size b (last block possibly short). Pin every r-coordinate using at least two names from a single block, or from the final incomplete block, by q singleton tests. There are O_{r,b}(k^(r-1)) such coordinates. Remaining coordinates are transversal across r full blocks. For each choice of those r blocks fix the index in the last r-2; now the residual is a b by b cross matrix in the first two blocks. If the pinned exterior coordinates vanish, each such cross matrix has rank <=1. Indeed the Plucker identity with the fixed r-2 anchor equates its 2 by 2 minor, up to sign, to the product of two pinned coordinates (the pairs from the same block). This identity follows by contracting a simple r-vector with the r-2 coordinate covectors and using the ordinary four-index identity for the resulting simple bivector. Contiguous blocks give consistent ordered signs. Each horizontal or vertical adjacent-coordinate linear read is physically legal: the common r-1 names are singleton shores, with the other two names on the one doubled shore. Positive weights give the displayed plus signs.

## Clean bank: two L shapes in a 2 by 3 rectangle

Take b=6, split each b by b cross matrix into 2 by 3 rectangles

    a b c
    d e f

and read a+b, a+d, c+2f, e+f. Four legal reads on six coordinates. In the joint kernel the two rows are (a,-a,-2f) and (-a,-f,f). The first and third columns have determinant -af. The first and second have determinant -af-a^2. The second and third have determinant -af-2f^2. Hence rank <=1 forces a=f=0 and the whole rectangle vanishes. Thus the full bank detects every simple p. For k divisible by 6 the count is exactly N-T/3 with T=6^r binom(k/6,r), giving the stated asymptotic. Other k use the same treatment with the incomplete block pinned.

Quantitative margin: let M=||p||_infinity and eps be the largest read magnitude. If a pinned coordinate realizes M, eps>=M. Otherwise take its 2 by 3 rectangle. The kernel-shaped matrix above differs entrywise by <=eps from the actual rectangle. Its minors differ from those of the actual rectangle by <=(4M+2eps)eps; actual minor magnitudes are <=eps^2 since the two same-block coordinates are pinned. When eps<=M, this bounds each kernel-shaped minor by 7M eps. Consequently a^2<=14M eps and f^2<=7M eps. But M<=2 max(|a|,|f|)+eps, impossible at eps<=M/100. This handles simultaneous small pinned errors, not just exact zero. Exact integer check: all outer products of a two-vector and a three-vector with components in [-3,3], 16,416 nonzero inputs, gave minimum observed normalized max residual 1/4 (not used in proof).

## One erasure distance: four reads on a 2 by 2 square

Use b=2. For square (a b; c d) read a+b, c+2d, a+c, b+2d. On a nonzero rank-one matrix at least two reads are nonzero. If both vertical reads vanish they impose distinct ratios of the two row factors wherever a column factor is nonzero; thus not both columns can be nonzero. A remaining horizontal zero read then forces the whole matrix zero, since the nonzero column has both entries nonzero. The horizontal-vertical argument is symmetric. After any single global deletion, all pinned coordinates still have at least one read; each square retains at least three. The construction therefore has distance at least two. Cost N+O(k^(r-1)), matching q=2. The same 16,416 rank-one integer tests restricted to their first two columns attained distance 2.

## q>=3: local complete graphs (even arbitrary residual tensors)

Use blocks of size b=q+1, fix r-1 names in the last r-1 selected blocks. The q+1 possible first-block names give q+1 exterior coordinates, all pairwise adjacent. Read each pair once using weights 1 and a distinct prime at one endpoint (arbitrary fixed orientation). On any cycle, product of the weight ratios in either direction cannot be 1, by unique factorization. For a nonzero vector with support S of size v in this complete graph, a zero read involving two nonzero endpoints must form a forest (cycles would force product 1 up to sign). At most v-1 internal reads can cancel. Each vertex has q incident edges. For v=1 the distance is q; v=2 the distance is at least 2q-2>=q. For v>=3 the distance is >=qv-e(S)-(v-1)>=(q/2-1)v+1, whose ceiling is >=q for q>=3. Therefore every nonzero input has at least q nonzero reads. This local graph code is stronger than required: no decomposability assumption. Each block costs q(q+1)/2 reads, so the global cost is qN/2+O(k^(r-1)). Finite local compactness gives a margin in the q-th largest residual on the sup norm unit sphere.

For q=2 the square proof also gives a uniform margin despite small pinned errors: if the q-th largest global residual were arbitrarily small compared to M, discard the one largest read, choose a maximum coordinate and normalize it to magnitude one. Retained singleton reads force the relevant pinned coordinates to zero in the limit. The limiting square has rank <=1, all retained readings zero, and a nonzero entry, a contradiction. Finite possible erased slots ensure a uniform positive constant.

## Structural transfers (distinct archive concepts)

- [March tournament Segre/hyperdeterminant investigation](https://github.com/eliottcassidy2000/math/commit/b02ef9adb2fd39b8f3ea8e7ac7ef805321adda13): carries the rank-one locus as an algebraic object rather than treating six cells as independent. Here the elementary minor equations, not the numerical hyperdeterminant, give the factorized decoder.
- [July anchored scalar rank-six Plucker flag](https://github.com/eliottcassidy2000/math/commit/b5aa7ef14d2b7cf957fd23db1ded4b7197ccf173): retain a named anchor while changing the remaining basis columns; here all but two of the exterior names stay fixed.
- [December Fibonacci escape from paired Pollock charts](https://github.com/eliottcassidy2000/math/commit/af149475479a5bbde668a022b41a38ea137d654c): affine lines can escape a prescribed union of pair charts; here linear relation kernels are deliberately chosen to escape the entire rank-one locus, rather than demand invertibility on all tensors.

Neither dimension counting alone nor a larger fixed bank is the point. The two-L model proves that one additional named site creates a genuinely nonlinear savings, while the robust budget has a different saturation mechanism. No assertion of optimal finite k in the O(k^(r-1)) term, no unrestricted Clifford physical compiler claim, and no conjecture about arithmetic primes is implied.
