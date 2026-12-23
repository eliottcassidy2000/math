# The sharp 3→5 jump for noncollinear polynomial recovery

Cycle 49/223. [Source 205](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000205-three-query-lcc-bound) discusses quadratic polynomial recovery along lines. This is an exact pure interpolation statement for minimal named evaluation relations, not a robust local-correction or coding-scheme claim.

## Theorem
Let q≥d+2 be a prime power, d≥1, and consider evaluations of all polynomials of total degree ≤d on affine F_q^r, r≥2. For a target O and a set S of distinct other points, write O recoverable if f(O) is a linear combination of f(x), x∈S, for all such polynomials. Then:

1. For |S|≤2d, recovery holds iff at least d+1 points of S lie on a single line through O.
2. An inclusion-minimal recovering set not collinear with O has size ≥2d+1, and equality is attainable in a two-line planar configuration.

Thus for quadratics the first line recovery uses 3 other points, and the first genuinely noncollinear minimal recovery uses 5; for quartics the corresponding pair is 5 and 9. This calibration is structural, not a claimed identity with Moore graphs.

## Proof
Translate O to 0. Partition S into radial classes by the lines through O. Put s=|S| and let m be the largest class size. We can partition S into at most max(m,ceil(s/2)) pairs or singles such that every pair lies in different classes. Indeed if m>s/2, pair all other points with distinct members of the largest class. Otherwise successively pair from the two largest classes; after removing the pair, the largest remaining class is still ≤ceil((s−2)/2), down to the last possible singleton. This is the standard exact matching bound for a complete multipartite graph.

For each such pair choose an affine hyperplane containing both but not O. This is possible because O is not on their connecting line. For a single nonzero point choose a hyperplane containing it but not O. The product of their defining affine linear polynomials vanishes at every S point but is nonzero at O. If s≤2d and m≤d, it has total degree ≤d, proving that O cannot be recovered. Conversely d+1 distinct other points on a line through O interpolate the restriction of any degree≤d polynomial to that line; hence they recover O. This proves (1).

For an inclusion-minimal recovering set, containing d+1 points on a line through O would force the entire set to be exactly those d+1. Hence every noncollinear minimal set has s≥2d+1. To attain it, choose two intersecting affine lines L1,L2 with intersection P≠O, and take d+1 distinct points away from P on each line, one of them O on L1. Each set separately interpolates the value f(P), giving an equality between the two interpolation sums. Every Lagrange coefficient is nonzero, since P is not among those points. Solving for f(O) recovers it using the remaining d points on L1 and the d+1 points on L2. Any radial line through O contains at most d other points (L1 has d; every other line meets L2 in at most one), so no subset of ≤2d can recover by (1). Thus the size 2d+1 is minimal. The field cap q≥d+2 ensures enough points on both lines.

## Independent exact test
Over F5² with degree 2, enumerated all 12,950 nonempty subsets of the 24 nontarget points of sizes 1–4. Direct Gaussian elimination on six evaluation coordinates (1,x,y,x²,xy,y²) verified recoverability iff a radial class contains at least three. The proof establishes all larger degree cases and the noncollinear sharp construction.

## Three historic roots
- [August FC3 collinear pure-power spline exclusion](https://github.com/eliottcassidy2000/math/commit/9d9bd1c6c12494086a3d25280c50165ba20ea276): separating explicitly collinear channels from genuine multivariate ones; here the hyperplane product gives the precise threshold.
- [Infinity-conic torus sextic fold-one/two/three packet](https://github.com/eliottcassidy2000/math/commit/b7b4e7da1fac1f4dc434896956f110a536c973d0): a reducible conic makes a concrete two-leg compatibility equation. The historical candidate is context, not invoked as a theorem.
- [July missing-region braid arrangement and Vandermonde](https://github.com/eliottcassidy2000/math/commit/c397be932819171ef4af5516be9d2abcef76630a): turning named incidences into an actual product of hyperplane factors, not an aggregate dimension count.
Peer's 27/125 and 3→5 discussion becomes a literal 3-to-5 transition in degree-two interpolation. For Collatz or Gilbreath the lesson is to ask for the smallest genuinely non-collinear certificate after the ordinary three-site relation, rather than asserting integer iterates are polynomial-evaluation points.
