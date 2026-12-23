# Odd-cut matching slack: a minimum rooted triangle frame and exact pair distances

Read the mathematical odd-cut slack and PSD factorization opening of [note 154](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000154-matching-no-small-sdp/README.md). Here no lifting gadget is used; we study the exact finite linear rank and physical row geometry of the usual perfect-matching slack table. This is not an improved exponential PSD rank theorem.

Let n>=6 be even, m=C(n,2), M a perfect matching on K_n with indicator vector x in R^m. For a k-set U let a_U be the indicator of its internal edges. For odd 3<=k<=n-3 the slack is
 S(U,M)=|delta(U) intersect M|-1 = k-1-2 a_U dot x.
Put D for the unsigned vertex-edge incidence matrix and V=ker D. It has dimension m-n since K_n is connected nonbipartite. The common mean matching vector is xbar=1/(n-1) times the all-one vector. Every x-xbar lies in V.

## Exact spectrum of the entire marked slack table

For uniform M, Cov(x)=alpha P_V, where P_V is the orthogonal projection and
 alpha=(n-2)/((n-1)(n-3)).
Proof: covariance entries have three kinds (same, sharing one endpoint, disjoint). On V, summing entries incident to the two endpoints of e, excluding e, gives -2y_e; disjoint entries sum to y_e. Substitute matching probabilities 1/(n-1), 0, 1/((n-1)(n-3)), respectively. The covariance is zero on the orthogonal complement because all matching degree sums are fixed.

Likewise the uniform k-set second-moment matrix E[a_U a_U^t] has scalar eigenvalue on V
 beta=(k)_2/(n)_2-2(k)_3/(n)_3+(k)_4/(n)_4
     =k(k-1)(n-k)(n-k-1)/(n(n-1)(n-2)(n-3)).
Same three-entry calculation. Its projection onto V has mean zero. Hence on the two normalized uniform counting Hilbert spaces the slack operator has exactly:
- constant singular value mu=(k-1)(n-k-1)/(n-1);
- nonconstant singular value 2 sqrt(alpha beta), multiplicity m-n;
- all other singular values zero.
In particular ordinary rank is m-n+1=C(n-1,2), independent of k. Stacking different odd cut sizes cannot increase this rank because all rows are affine linear functions of x in the same degree-one matching frame. Real PSD factorization size must be >=n-2 by r(r+1)/2>=ordinary rank; the source's exponential result is much stronger and uses other ideas.

For an exact common-frame read, centered slack over all k-sets yields
 x-xbar=-(1/(2 beta)) E_U[(S(U,M)-mu) P_V a_U].
Thus the spectral shell has one exact scalar calibration, but named projections recover the actual matching.

## Minimal linear spanning bank: all triangles through one root

Fix vertex v and keep precisely the C(n-1,2) triples {v,a,b}. Their rows are linearly independent as functions of M, so this is a rank-minimal spanning bank for every odd slack row.

Proof: suppose coefficients c_ab give a zero linear combination. The edge vector w=sum c_ab a_{vab} must be orthogonal to all matching differences and hence to V (covariance positive on V). Thus w_ij=z_i+z_j for some vertex weights. For a,b not v, c_ab=z_a+z_b, while w_va=sum_{b!=a,v} c_ab=(n-3)z_a+sum_{b!=v}z_b=z_v+z_a. Because n>=6, this implies every z_a off v is equal, making all c_ab equal. The mean of each root triangle slack is the same positive mu, so the zero linear combination forces c_ab=0. This attains the exact rank without a massive odd-set bank.

## Physical row information and fault budget

For k=3 the slack is 0 or2. In the rooted triangular bank, let u be the true partner of v. The 0 cells on the pair-board of the other n-1 sites form exactly the star centered at u plus the (n-2)/2 matching edges on the remaining sites. The unique high-degree vertex is u (degree n-2; the other sites have degree 2). Therefore the root chart recovers all named matching edges even without matrix inversion.

For two matchings with the same partner u, their Hamming distance in this bank is exactly the size of the symmetric difference of their remaining matching edges, minimum 4. If the partners differ u,w, let j be the number of common matching edges off the root. Each zero-set has (n-2)+(n-2)/2 edges; the overlap consists of edge uw, one edge of each remaining matching in the opposite star, and j common matching edges. Thus distance =3n-12-2j. Since j<=(n-4)/2, this is >=2n-8, attained by exchanging the root along one alternating 4-cycle while keeping everything else. So minimum distance of the full rooted bank is exactly 4, one error correctable or three announced erasures; changing the named root partner costs much more at large n than just changing remote matched pairs. This is a finite dictionary for matching geometry, no claim of a new decoding algorithm for any cryptosystem.

All pair comparisons at n=6,8,10 (15,105,945 matchings respectively) independently replayed: same-partner minima 4,4,4; changed-partner minima 4,8,12.

## Connections

- [Petersen endpoint short affine relations](https://github.com/eliottcassidy2000/math/blob/main/research/petersen-endpoint-short-affine-relations-two-three.md): named endpoints rather than only total overlap make a finite frame.
- [Rooted score-one defect](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/rooted-tournament-score-one-defect-and-regular-deletion-cuts.md): the high-degree root is recovered from a named deletion chart.
- [Robust Hall rectangles](https://github.com/eliottcassidy2000/math/commit/1ea931f4bb2fd6e1a9cc173eda9a711e1fe885b8): bipartite k-factor absence is captured by intrinsic deficient rectangles, while nonbipartite odd-cut slack has a common degree-two moment frame.
- Neményi's generic polynomial seam rank on D forests versus special repeated-point conics illustrates the same distinction between a truly independent marked frame and counting dimension alone.
