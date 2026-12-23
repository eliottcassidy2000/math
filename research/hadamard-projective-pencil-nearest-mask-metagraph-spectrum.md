# Spectral metagraph of nearest projective pencil masks

From [the exact pencil-mask intersection metric](https://github.com/eliottcassidy2000/math/commit/20df9bdcb204cdf82ee4a63db7caa241a97b2f34), define a graph connecting distinct masks at the smallest nonzero Hamming distance in the full equality family. The field hypotheses for completeness of the mask family are those of the earlier theorem (with Cauchy's quadratic extension); the graph of the pencil masks themselves is defined independently.

For d>=3 under the earlier large-q bound, this nearest graph is a disjoint union of Johnson graphs J(q,d), one per affine line of the dual space. Indeed the nearest move changes exactly one chosen hyperplane while preserving the whole pencil. The number of components is q^(r-1)L.
For d=2, it is instead connected and has an explicit real spectrum, as follows.

## The quadratic nearest graph

Put N=q^r, L=(N-1)/(q-1), b=NL/q (number of affine lines), F=NL (number of point-line flags). Vertices are the unordered pairs of distinct points of AG(r,q) in the dual chart. Two pairs are adjacent iff they share one point and their three distinct points are NOT collinear. This follows immediately from the earlier exact intersection metric. Degree is 2(N-q): at either endpoint, any new point outside the original line is allowed.

Connectivity: the ordinary line graph of the complete graph on N points is connected. Any transition between pairs sharing an endpoint x but with collinear other endpoints y,z can be replaced by two legal transitions through {x,w} with w outside the line (r>=2). Thus every vertex is reachable, while every cubic-type nearest component keeps its pencil fixed.

## Spectrum (q>=3)

Let B be the unsigned incidence between points and unordered pairs; let C be the unsigned incidence between point-line flags and unordered pairs, recording both flags on the line of the pair. Then the adjacency matrix is exactly
  A=B^T B-C^T C.
Diagonal 2 cancels; pairs sharing an endpoint but on the same line cancel, while those on different lines contribute one. If R sums flags at each point, B=RC and A=C^T(R^TR-I)C.

On flag space let U consist of functions constant among flags at the same point, W functions constant among flags on the same line, and P_U,P_W their orthogonal projections. Then
  R^TR=L P_U,
  CC^T=(q-2)I+q P_W.
Indeed each line's block is the incidence of K_q, with diagonal q-1 and off-diagonal 1. For q>=3 this is positive definite, so C is surjective. The matrix A on the image of C^T is similar to
  (L P_U-I)((q-2)I+qP_W),
and the kernel of C contributes zero eigenvalues.

The normalized point-line incidence matrix has squared canonical correlations equal to the eigenvalues of ((L-1)I+J)/(Lq), since every pair of distinct points lies on exactly one line. There is a common constant direction with squared correlation one; the N-1 remaining correlations have common square sigma^2=(L-1)/(Lq). W has b-N further directions orthogonal to U. On the orthogonal complement of U+W both projections vanish.

Hence the entire spectrum is:
- 2(N-q), multiplicity 1 (constant direction);
- lambda_+,lambda_-, each multiplicity N-1, the roots of
  lambda^2-(q-1)(L-3)lambda-2(q-2)(N-q)=0;
- -2(q-1), multiplicity b-N;
- -(q-2), multiplicity F-N-b+1;
- 0, multiplicity C(N,2)-F.
For the paired roots take a plane spanned by unit point and line directions with inner product sigma. The product of the two projection-polynomials has trace (q-2)(L-2)+q(L sigma^2-1)=(q-1)(L-3), and determinant -2(q-2)(q-1)(L-1). This proves the formula without numerical diagonalization.

At q=3,r=2 there are 36 vertices and degree 12, eigenvalues 1±sqrt(13) each multiplicity 8, -4 multiplicity 3, -1 multiplicity 16. At q=3,r=3 there are 351 vertices and degree48. Triangular and tetrahedral incidence enter the actual spectrum, not simply the number of masks.

Exact direct adjacency checks of tr(A^2),tr(A^3) at (q,r)=(3,2),(5,2),(3,3) gave (432,2160),(12000,204000),(16848,387504), all equal to the spectral trace formulas. The full general spectrum is analytic.

Three archive links: [Bass-Ihara cycle dictionary](https://github.com/eliottcassidy2000/math/commit/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b), [signed Petersen Gram rank](https://github.com/eliottcassidy2000/math/commit/ef179f2d4b0b249b2f4fd213f1256b2c9e17786f), [tournament converse integral eigenlattice](https://github.com/eliottcassidy2000/math/commit/767578a48e7c920009e4d66f8686eaae27489ca1). The comparison between moving an actual named component and preserving a whole pencil gives a sharp degree-2 versus degree-3 connectivity transition. This is a finite metagraph of pencil masks, not an identification with the tournament metagraph.
