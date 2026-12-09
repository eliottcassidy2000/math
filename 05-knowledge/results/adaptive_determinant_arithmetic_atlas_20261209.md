# A discrete arithmetic atlas: adaptive landmarks, overlap ranks, and reconstruction

December 9, 2026. Builds on the [arithmetic tournament comparisons](arithmetic_comparison_atlas_20261208/TOURNAMENT-SHADOWS.md), [four-point arithmetic boundary and height](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md), [ordered jet lattices](ordered_overlap_jet_lattice_nonvanishing_20261209.md), [square–hexagon gluing](prime_square_hexagon_fermat_moore_gluing_20261209.md), and [the square-knot bit](square_knot_rh_bit_eighth_wedge_39_20261209.md). The aim is an exact finite architecture for questions with a height or precision budget, not a claim that a finite unweighted graph encodes all number theory.

## 1. Vertices are marked rational directions; local views are rooted congruence trees

Represent x=a/c by a primitive pair v=(a,c). For p a prime and depth r, a node of the local view is a primitive pair modulo p^r up to unit scaling. Joining nodes to their reductions gives a root with p+1 children, and p children at each later node. This is the usual rooted view of the [Bruhat–Tits tree](https://ncatlab.org/nlab/files/CasselmanOnBruhatTitsTree2014.pdf#page=39).

Two marked directions have equal depth-r addresses iff p^r divides det(v,w). To prove it choose a coordinate of v that is a unit at p; the determinant congruence forces the proportionality, and the scale is itself a unit because w is primitive. Thus the maximum common prefix length is exactly v_p det(v,w). The angular order at infinity gives an interval perspective, with exact real separation |det(v,w)|/(cc') when denominators are positive. These describe one underlying comparison, but a local sign alone is not the determinant. At primes that support the prior Paley orientation one can attach a tournament sign to its unit part. Keep valuations or actual residues whenever the contemplated transport calls for them.

A concrete adaptive example is 9/25 versus 16/25. Their x and 1−x square classes all agree, so no eligible quadratic orientation test on those entries at a good prime separates them. At 7 they have the same first digit but split at depth two, and at 5 they agree through depth two but split at depth three: the determinant magnitude is 175=7·25. This does not require keeping both prime views at full precision. One can refine the 7-view as soon as that pair is the ambiguity one needs to separate.

## 2. A sparse graph of landmark comparisons forces the dense graph

For normalized vector marks v_i, write D_ij=det(v_i,v_j). If D_12 is a unit in a local chart, then all other edges are forced by the two landmark rows:

    D_ij = (D_1i D_2j − D_1j D_2i)/D_12.

Equivalently this is the integral Plücker identity with a unit pivot. Conversely, given those readings, put v_1=(1,0), v_2=(0,D_12), and v_i=(−D_2i/D_12,D_1i). They realize the edge data precisely when the remaining readings satisfy the formula. The reconstructed v_i are primitive exactly when at least one of the two marked readings is a unit. Thus 2m−3 determinant scalars generate the complete relational graph on m marks in this chart. This parameter count is sharp for generic normalized determinant data over a field: the displayed pivot and two values for each nonpivot vertex vary independently. It is not a lower bound for every compressed question on unscaled projective points.

The choice of landmarks adapts. If no pair is transverse mod p, all primitive directions lie in one mod-p leaf. Move that leaf into an affine chart with a unit denominator, and let e be their common prefix depth (minimum pair determinant valuation after unit normalization). Write x_i=x_0+p^e z_i. On the z_i there is now a unit pivot unless every mark coincides. All normalized determinants are computed there, then transported by the common factor p^e and the chosen unit frames. This is why multiple perspectives need not be multiple copies of the dense data. If only valuations are available, the Plücker equation says the smallest valuation among its three products must occur at least twice; the first unit cancellation still needs the actual unit readings. A bare tournament, or even an unlabeled ultrametric tree, cannot in general resolve it.

## 3. Exact rank price for putting several views at the same prime together

For each announced depth r_i and primitive local direction v_i, the vector lattice allowed by that observation is

    Λ_i = R v_i + p^(r_i) R²,     R=Z_p.

Choose a deepest view (v_*,r), and put d_i=v_p det(v_*,v_i), with infinity for a zero determinant. Then the intersection in a basis starting with v_* is exactly

    Λ = p^e R ⊕ p^r R,     e=max_i (r_i−d_i)_+.

Indeed a vector passing the deepest constraint has coordinates (x,p^r y). The other determinant constraint contains p^r y times an integral coefficient; since r≥r_i this disappears at its required precision. What remains is precisely x divisible by p^(r_i−d_i) if that exponent is positive. The result is independent of the choice among deepest marks as an integral lattice, even if its coordinates differ. In particular:

* If e=0, the shared information is exactly the deepest branch, with index p^r; summing the depths would overcharge repeated observations.
* If e>0, every shared vector is imprimitive at p. Thus the graph packet has **no** projective point there. The exact extra index p^e measures this disagreement; it is not an extra successful observation.

Independent prime coordinates combine by CRT, with indices multiplying. This gives a two-coordinate analogue of the prime hexagon and repeated square: different places may be merged in any order, while same-place constraints require a determinant collision test at a common depth. The ordering graph alone cannot detect inconsistency. For integral transport and duality the unit factors from the earlier square–hexagon calculation are still additional marked data.

## 4. A stopping certificate against every rival, not merely the sampled ones

For consistent local lines at depths r_p, put M=∏p^(r_p). Fix an archimedean interval I⊂[0,1] of width δ, and consider primitive points a/c inside it with c≤H. Two such points satisfying the same local views have determinant a multiple of M but magnitude at most H²δ. Moreover distinct allowable fractions are at least M/H² apart. Therefore

    number of possible points ≤ 1+floor(H² δ / M);
    M>H²δ forces at most one point.

This gives a quantitative exchange: one more p-adic digit multiplies M by p; one real bisection halves δ. These are different views, but their contributions to the separating certificate add on the log scale. One can stop as soon as this budget certifies uniqueness, or sooner using a known candidate's denominator c in place of one H. The H² scale cannot be uniformly replaced by o(H²) on [0,1]: the fractions 1/H and (H−2)/(H−1), both primitive and height at most H, have determinant magnitude M=H²−3H+1, so coincide in every projective view comprising this modulus.

An exact rival-list version avoids solving any special congruence afresh. Given one primitive solution v, choose u with det(v,u)=1. All integral rivals are w=h v+kM u. Primitivity is gcd(h,kM)=1, and the height and interval conditions are linear inequalities in (h,k). One can enumerate k in its determinant budget and then h in the interval determined by those inequalities. If the interval contains the candidate as an interior point and there is no height cutoff, infinitely many larger solutions still pass the same finite packet: take k=1 and h→∞ coprime to M. They converge to v's slope. This is a structural limit of finite views, not a failure of the encoding.

## 5. Where an arithmetic theorem would live in this geometry

For the four-point packet (0,1,∞,a/c), set b=c−a with 0<a<c and gcd(a,c)=1. At a finite prime there is at most one boundary collision: the moving mark approaches 0,1,∞ according as p divides a,b,c. The local common-prefix length is v_p of the indicated integer. The total boundary **support** cost is log rad(abc), while the height is log c. Accordingly the arithmetic abc problem here is a bound on height by truncated support, not reconstruction from a set of already-known deep addresses. Our finite certificate is charged again for every depth digit. It cannot by itself replace the full-depth budget by truncated support. That distinction remains even when all local overlaps are exact.

For comparison the characteristic-zero polynomial Mason–Stothers proof has a concrete additional operator. From A+B=C take W=A' B−A B'. The products A/rad A,B/rad B,C/rad C divide W, using the same Wronskian up to sign with any two of A,B,C. Therefore multiplicity beyond the first is forced into a common factor of W. Comparing with deg W≤deg A+deg B−1, choosing C of maximal degree, yields deg C≤deg rad(ABC)−1. This works for coprime polynomials not all constant, where W≠0 by characteristic zero. See the [formalized Mason–Stothers theorem](https://isa-afp.org/entries/Mason_Stothers.html). The arithmetic model needs a genuinely global small nonvanishing witness with a comparable relation between divisibility and size; a saturated local graph is not such a witness. A useful candidate must pay locally for excess depth (like W does) while its archimedean cost stays within a support budget. This specifies what to prove before claiming an absolute-geometric argument could import the function-field estimate.

In [Scholze's flow framework](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) these graph views would be shadows of a richer comparison, not a replacement for Frobenius, integral duality, or global cohomology. The constructive result here is that many views can be fused using rank-two landmark charts, a solved local compatibility test, and an exact stop rule; which remaining global estimate one wants determines what additional observable must be sought.
