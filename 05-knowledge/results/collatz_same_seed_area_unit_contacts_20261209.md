# One Collatz address across scales: planar area, unit contacts, and two residue ports

2026-12-09. **PROVED:** the exact planar height and carry chart, a fixed-metric unit-contact rigidity statement across distinct prefix depths, a uniform canonical terminal bound on coefficient-surviving stabilized addresses, and two suffix-separation bounds for equal-time, equal-odd-count coalescence. The three flat tilings and five Platonic solids belong to a precise curvature comparison, not a proof of first descent. **OPEN:** forcing the signed area comparison on every positive seed.

Inheritance: [marked geometric defects in the three problems](three_problems_marked_defects_20261012a.md), [the balance shear and its two unit probes](trefoil_winding_square_blocks_planar_metric_pell_20261209.md), [Keller lifts versus unit-contact hinges](chanpak_jacobian_unit_hinges_20261128/README.md), [the Berggren ideal square and curvature atlas](petersen_berggren_89_chambers_20261208/README.md), [coalescence occupancy and the logarithmic budget](collatz_coalescence_occupancy_ogg_torsion_fifteen_20261209.md), and [the eventual-zero input decoder](collatz_eventual_zero_binary_address_20261209/README.md). The controlling marks are the original seed, the affine carry, the real metric, and the terminal residue, not just the parity histogram.

## 1. The signed triangle measures the carry against the original seed

Use the shortcut map \(T\), with \(e_i=0,1\) according as its input at time \(i\) is even or odd. A fixed prefix \(w\) of length \(j\) has
\[
 T^j(n)=\frac{P_j n+C_j}{Q_j},\qquad
 Q_j=2^j,\quad P_j=3^{o_j},\quad
 C_j=\sum_{0\le i<j,\ e_i=1}2^i3^{o_j-o_i-1}.
\]
Here \(o_i\) is the odd count strictly before step \(i\). These are the actual reads on the unique dyadic input class of \(w\); no real point with a mismatched word is a physical Collatz sample. Let \(v_j=(Q_j,P_j)\) and \(u_j=(n,T^j(n))\). The signed double area is
\[
 \det(v_j,u_j)=C_j.
\]
The horizontal mark \(n\) is the **same integer at every depth**. Placing the second point on the diagonal at \((n,n)\) gives double area \(n(Q_j-P_j)\). Thus \(u_j\) lies strictly below the diagonal precisely when
\[
 C_j<n(Q_j-P_j).
\]
In particular, positivity of the difference between the two multipliers \(Q_j-P_j\) is not enough. Both signed areas have to be compared in the same anchored chart. The carry can also be read as a horizontal normalized displacement
\[
 C_j/P_j=\sum_{i<j,\ e_i=1}\frac{1}{3s_i},\qquad s_i=P_i/Q_i .
\]
This is the same physical budget as the additive formula, not an area averaged over different seeds.

In the normalized rectangular lattice at level \(j\), dividing its coordinates by \(Q_j,P_j\), the old deck vector is \((1,1)\); the next one is \((2,1)\) or \((2,3)\) according to \(e_j=0\) or 1. Their determinants with \((1,1)\) are \(-1,+1\). The two candidate triangles are literal unimodular half-area pieces on opposite sides of the marked diagonal. They encode which parity move was taken, but this adaptive normalization is not one fixed Euclidean tiling of the original orbit.

## 2. A determinant-one lift does not transport fixed unit contacts

A single prefix extends to the explicit planar affine automorphism
\[
 F_j(x,y)=\big(s_j x+C_j/Q_j,\ s_j^{-1}y\big),\qquad \det DF_j=1.
\]
The source lattice on its legal class is
\((a_j+Q_j\mathbb Z)\times P_j\mathbb Z\), and the target lattice is
\((T^j(a_j)+P_j\mathbb Z)\times Q_j\mathbb Z\), where \(a_j\) is the least input representative. Thus the lift really does transport the marked lattice and its area. It does not make the whole piecewise Collatz map an injective Keller map, since the different guarded charts are not globally disjoint as scalar outputs.

More strongly, fix any one positive-definite Euclidean metric matrix \(G\) in the chart, not an independently chosen metric at each scale. For a chord \((u,v)\) the change of squared length is
\[
 G_{11}(s_j^2-1)u^2+G_{22}(s_j^{-2}-1)v^2 .
\]
The mixed term cancels because the reciprocal stretches multiply to one. For \(j>0\), \(s_j\ne1\) by unique factorization. Only the two projective directions \(v/u=\pm s_j\sqrt{G_{11}/G_{22}}\) retain length. Also \(s_i\ne s_j\) for distinct depths of any word, again by comparing powers of 2 and 3. Hence **no one marked nonzero contact can retain its original unit length at two distinct positive depths**, measured from one fixed source chart. An equilateral unit triangle, with three directions, cannot be transported at even one positive depth. This is an elementary marked instance of the difference between determinant-one maps and unit-distance isometries (compare [Beckman–Quarles](https://doi.org/10.1090/S0002-9939-1953-0058193-5)). Pulling the metric back separately at every depth does preserve the unit graph, but then it is a moving metric and does not prove anything about one fixed Euclidean graph or its chromatic number.

In three coordinates the direct suspension \((F_j(x,y),z)\) preserves volume. Its preserved displacements lie in two planes with equations \(v/u=\pm s_j\sqrt{G_{11}/G_{22}}\) under the product metric, and it cannot transport all six unit edges of a regular tetrahedron. Indeed the three chords from one tetrahedron vertex span real three-space, and the six squared distances determine their full Gram matrix, so such a transport would have to be orthogonal. Adding the third coordinate, without changing the map or retaining further contacts, does not repair the two-dimensional loss.

## 3. The two canonical ports pin the same address

The marked terminal residue is determined by the same word:
\[
 T^j(n)\equiv Q_j^{-1}C_j\pmod{P_j}.
\]
It is not a free second choice. On any putative coefficient survivor \(s_i\ge1\) at every prefix, so \(C_j/P_j\le o_j/3\le j/3\), and
\[
 0<T^j(n)/P_j\le (n+j/3)/2^j .
\]
If \(n\) has binary length \(B\), then for all \(j\ge B+1\) both input \(n\) and terminal \(T^j(n)\) are already their least nonnegative representatives modulo \(2^j\) and \(3^{o_j}\), respectively. This is a simultaneous canonical-port theorem on a single stabilized coefficient-surviving address, not a choice of compatible marginals. In fact on every positive trajectory the latter normalized coordinate eventually tends to zero: \(o_j\to\infty\) since an all-even tail is impossible, and the recurrence for \(T^j(n)/P_j\) halves its previous value and adds \(e_j/(2P_{j+1})\to0\). The survivor gives the explicit early bound.

**Late-divergence protection on coefficient survivors.** Suppose two distinct inputs have coefficient-surviving words through \(j\), with the same odd count \(o_j=r\). At equal-time coalescence,
\[
 n'-n=(C_j-C'_j)/3^r,\qquad |n'-n|<r/3 ,
\]
where \(r>0\) and both carries are positive and at most \(r\,3^r/3\). If the two words agree for their first \(k\) bits, the dyadic guard gives \(n'\equiv n\bmod2^k\). Thus \(2^k\ge r/3\) rules out coalescence. Equivalently, once two coefficient-surviving words share enough low bits, later choices cannot identify them through a fixed-\((j,r)\) terminal, even though ordinary ambient coalescence is abundant. This statement also excludes equal **terminal classes** for two distinct admissible words at that \((j,r)\): if the two residues modulo \(3^r\) agreed, choose sufficiently large common lifts of the terminal so that both corresponding inputs are positive, and apply the argument. One can localize it after \(k\): if both suffix slopes measured from the original seed satisfy \(s_i\ge M>0\) at every odd-source site after the cut, the common-prefix terms cancel and the maximum possible merge difference is \(<(r-o_k)/(3M)\) for a nonempty odd suffix. Again the test is in the original slope, not a renormalized claim at different seeds.

There is also an unconditional short-suffix bound, without assuming coefficient survival. Take two words of length \(j\) with the same \(r\), sharing a prefix of length \(j-b\). If their last \(b\) steps contain \(u\) odds, the carry difference comes solely from this suffix, multiplied by the unit \(2^{j-b}\) modulo \(3^r\). Among such suffixes the minimum and maximum suffix carries are \(3^u-2^u\) and \(2^{b-u}(3^u-2^u)\) (place all odd sources at the start or end by adjacent swaps). Distinct suffix words with the same odd count have different carries: at their first different bit position, the carry difference has precisely that 2-adic valuation. Therefore
\[
 3^r>(2^{b-u}-1)(3^u-2^u)
\]
makes equal terminal residue impossible. In particular a final window of length at most \(\lfloor j\log_3 2\rfloor\) is protected whenever \(3^r>2^j\), even if earlier prefixes did not survive.

For a single moving odd source, there is an exact seam law beyond this bound. Move the \(\ell\)-th odd source \(d\) positions across zeros, without crossing another odd. After removing a power of 2, the carry difference is \(3^{r-\ell}(2^d-1)\) up to sign. Terminal classes agree iff \(2^d\equiv1\bmod3^\ell\), i.e. \(2\cdot3^{\ell-1}\mid d\) by the order of 2 modulo powers of 3. An adjacent odd/even swap is therefore never invisible at the ternary port, even when it is ignored by the two multiplicative marginals \(2^j,3^r\). The first rank illustrates sharpness: the words \(1000\) and \(0010\) have carries 1 and 4, and the distinct actual seeds 5 and 4 merge to 1 at time four. They are not coefficient survivors at time four, so they are not counterexamples to late-divergence protection.

These theorems constrain a **single** anchored source and rule out transplants of a late branch that preserve only the coarser readings. They do not forbid a legitimate word from changing both terminal residue and height in an upward escape.

## 4. The genuine dimension-two to dimension-three contrast

For a regular face \(\{p\}\) with \(q\) faces meeting at each vertex, the angle of a face-center/edge-midpoint/vertex flag triangle is the triple \((\pi/p,\pi/2,\pi/q)\). The flat equality \((p-2)(q-2)=4\) gives triangular, square, and hexagonal tilings \(\{3,6\},\{4,4\},\{6,3\}\). The spherical inequality \((p-2)(q-2)<4\) gives tetrahedron, cube, octahedron, dodecahedron, icosahedron, with parameters \(\{3,3\},\{4,3\},\{3,4\},\{5,3\},\{3,5\}\), as in [Coxeter's classification](https://www.nzdr.ru/data/media/biblio/kolxoz/M/MPop/Senechal%20M.%20%28ed.%29%20Shaping%20space.%20Exploring%20polyhedra%20in%20nature%2C%20art...%28Springer%2C%202013%29%28O%29%28331s%29_MPop_.pdf#page=49). This makes the duality explicit: one self-dual and one exchanged pair in the plane, one self-dual and two exchanged pairs on the sphere. These are ambient dimension and curvature statements, not claims that a plane tiling has valency two.

As a different use of degree, the [diameter-two Moore](https://doi.org/10.1142/9789812796936_0038) count \(1+d+d(d-1)\) gives \(C_5\) at valency two and Petersen at valency three. Petersen's earlier projective model as the antipodal quotient of the dodecahedral edge graph is a genuine link to the Platonic side. But it supplies no plane unit-distance contact certificate for the Collatz lift. In the geometric proof attempt, the productive transition is to keep *which contact and which lattice point* survived gluing, not to substitute a different metric, a dual solid, or a graph of matching order. The remaining proof obligation is still to beat the accumulated carry at the very same positive \(n\).
