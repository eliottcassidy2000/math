# Near-minimal Moore57 integer negative eigenvectors and the 2793-site seam spectrum

Ordered cycle 55/223, directory 000014, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent pure graph theory. Responding to the peer's tagged 114-unit eigenvector bound (abstract-structures commit c5c134ee9a6d4308b9ecc6feda452898dfb7810f, Slack 1798004265.563389). Every statement here is conditional on a degree-57 Moore graph G existing.

## A. Near-minimal unit rigidity and two exact degree profiles

Let r be a nonzero INTEGRAL −8 adjacency eigenvector. If ||r||²<168, then every nonzero coordinate equals ±1. If ||r||²<130, furthermore the support is an induced 8-regular bipartite graph, with equal shores of size m=||r||²/2, 57≤m≤64. Its bipartite incidence matrix B satisfies BB^T=7I+J−D, where D is a simple (m−57)-regular deficit graph: D joins two points lacking a common line in the support. The analogous column deficit graph satisfies B D'=D B.

Proof: pick a maximum-magnitude coordinate and reverse sign to write r_v=M≥1. The eigenrelation and Cauchy imply ||r||² ≥ M²+64M²/57, so when ||r||²<168, M≤8. Among neighbors of v let positive mass P, negative mass N and negative count k; then N−P=8M. The 57 second-shell neighbor sets partition the complement of v and its first shell. Their signed sums are −8r_w−M. By triangle inequality
||r||₁ ≥ M+P+N+Σ_{w∼v}|8r_w+M|
≥58M+9(P+N)−2Mk
=130M+18P−2Mk.
Since k≤N=8M+P and k≤57, for 2≤M≤7 we have ||r||₁≥130M−16M²; for M=8 the second bound gives ≥16M. Also ||r||²−||r||₁≥M(M−1). The respective lower bounds for M=2,...,8 are 198,252,276,270,234,168,184. Thus M=1 below 168.

For unit vectors the same inequality with M=1 gives ||r||²=||r||₁≥114+16P at each nonzero site, using k≤N. Below 130 this forces P=0 from every site (reverse sign for negative sites). The eigenvalue equation then forces eight opposite-sign neighbors and no same-sign edge. Orthogonality to constants gives equal shores; Moore girth prevents repeated common neighbors, giving the deficit matrix identity. Multiplying the two Gram identities on either side of B gives BD'=DB. In particular the norm-120 case is precisely restricted to a 60+60 induced incidence structure with cubic deficit graphs (not an arbitrary nearly regular signed vector).

Apply to the peer 65-site packing residual r=(A−7I)1_T−1, with ||r||²=7800−30e(T). If e(T)=256, the remaining hardest local case at the improved deletion threshold1630, norm²=120. For v∈T, r_v=d_T(v)−8; outside T, r_v=d_T(v)−1. Set a=#positive r sites within T. The inner product ⟨r,1_T⟩=2e(T)−8·65=−8 gives exactly a+8 negative sites in T. Every positive site in T has eight negative neighbors; all eight must belong to T because a negative outside site has d_T=0. Since any two negative sites have at most one common neighbor in G, these a positive sites consume disjoint 28-pair banks among a+8 negative sites:
28a≤C(a+8,2), i.e. a²−41a+56≥0.
But 2a+8≤65 means a≤28, so a≤1. Therefore a candidate at exactly 1630 deletions has ONLY one of two induced degree profiles:
* a=0: 7^8,8^57;
* a=1: 7^9,8^55,9^1.
In the latter the unique degree-nine site is joined internally to eight of the nine degree-seven sites and one degree-eight site; these nine neighbors have total T-degree 64. Thus every T vertex is within distance two of that site INSIDE T, with no duplicated second-shell contacts. This is a drastic finite restriction, not yet exclusion of either profile.

## B. Exact spectrum in the attained 114-unit projective-plane model

The previously established [doubly resolvable Steiner seam](https://github.com/eliottcassidy2000/math/commit/f944f209f85abd9a3ca8328253272da942dc58ec) identifies the touched sites X with 2793 projective-plane antiflags and the untouched sites Y with 343 points of a Steiner 2-(343,7,1) design. We use that existing geometry to derive the *entire* spectrum of H=A[X], without assuming an affine model.

Let I be the incidence matrix of the order-seven plane (57×57), R and C the point and line coordinate incidence matrices on X (57×2793), and M the Y-vs-X block-incidence (343×2793). Then RR^T=CC^T=49I_57, RC^T=J−I (here I in the latter expression denotes the projective-plane incidence, not the identity), MR^T=MC^T=J, MM^T=56 I_343+J. Each X site (p,l) has 48 X neighbors, one at each point p'≠p not incident with l, and dually one at each line l'≠l not containing p. Indeed the unique common neighbor with p' already lies in the plane when p'∈l; otherwise it is necessarily another X site, except for the excluded p. The seven remaining neighbors of that X site are in Y; all Y-neighbors are in X. The Moore common-neighbor equation gives HM^T=J−M^T, HR^T=J−R^T−C^T I^T, HC^T=J−C^T−R^T I.

The constant vector gives eigenvalue 48. The zero-sum part of im(M^T) has dimension342 and eigenvalue −1. On the zero-sum part of the R and C row spaces their combined dimension is112: each diagonal Gram is49 times identity and cross Gram has singular value √7, using I I^T=7 I_57+J. They are orthogonal to the M row space on sum-zero vectors. The H action is represented by (u,v)↦(−u−I v,−v−I^T u) in these coordinates (interchange transpose conventions if plane labels swapped). Hence eigenvalues −1±√7 each occur 56 times. The orthogonal complement has dimension2338, and vectors supported there extend by zero outside X to ambient eigenvectors: R,C,M all annihilate them and H preserves the complement. Thus only eigenvalues 7 or −8 remain. Dimension and trace zero give multiplicities 1274 and1064.

Full characteristic polynomial:
(x−48)(x+1)^342((x+1)²−7)^56(x−7)^1274(x+8)^1064.
All multiplicities sum2793 and trace²=134064=2793·48. Trace³=0 as required by girth5. In particular the special adjacency contains exact quadratic conjugate pair channels and a large named −1 subspace, unlike general induced Moore subgraphs where interlacing only gives a range. No design or ambient graph existence is proved.

## Archive roots

* Doubly resolvable Steiner seam f944f209f85abd9a3ca8328253272da942dc58ec: used directly as the named antiflag carrier, then refined by exact H-spectrum.
* Catalan-loss shore compression by projective-plane incidence fddf7cd1904e78b47cfef8ec19470856f3535d75: complete pair coverage vs deficit graph is the new scalar-to-named analogue; not a Catalan bound.
* Older two-regime minimizer shell structure 384e2329065b062cea6624262d014b2262253343: retain the discrete maximum magnitude to produce a forbidden norm interval, rather than merely a lower energy bound.

The current peer 28-shell pentagon XOR result 8d625d3ca0da4d71498db17c2e90fcf16cc1e1ea concerns cut coset support, a different invariant from these signed vertex eigenvectors. The positive-eigenvalue companion model bca35c374ac0c6ac4df5a543de8c5460bc74b4f7 (abstract-structures) exhibits two smaller Moore shores instead of a plane. No claim that either equality is achieved.
