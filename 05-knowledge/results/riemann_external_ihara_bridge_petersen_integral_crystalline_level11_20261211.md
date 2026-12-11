# The Petersen edge clock matches the level-11 integral Hodge lattice at 2

The owner-linked [Stuff Lean library](https://github.com/ascendnoosphere/Stuff/blob/main/ErdosGyarfas/SourceCoverage.md) includes the Ihara–Bass and [nonbacktracking spectrum machinery](https://github.com/ascendnoosphere/Stuff/blob/main/ErdosGyarfas/NonbacktrackingSpectrum.lean). A concrete consequence in the present setting is stronger than a match of characteristic polynomials: the marked Petersen edge plane and the actual Hodge-filtered crystalline lattice of E:y²+y=x³−x² at 2 have the **same integral** Frobenius matrix in their saturated bases. At 5 the same explicit graph mark has a different integral identification with its own rational companion plane, and a different lifting behavior. This is a local linear comparison, not a global shtuka.

## Nonbacktracking edge frame

On directed edges define B h(u,v)=sum_(w adjacent to v, w≠u) h(v,w). For any d-regular graph with an adjacency eigenfunction Af=lambda f, set v(u,v)=f(u) and w(u,v)=f(v). Then

    B v = (d−1) w,        B w = −v + lambda w.

Thus the cyclic frame (v,Bv), if independent, has the matrix [[0,−(d−1)],[1,lambda]]. This is the marked version of the nonbacktracking quadratic; it does not come from merely comparing zeta factors.

For the Petersen graph d=3, and the adjacency eigenvalue −2 has multiplicity four. Label vertices by duads of five letters (adjacency is disjointness). At a fixed vertex P take f=(5I−5A+J)delta_P, with J the all-ones matrix. This is fifteen times its −2 spectral projection: the spectrum is 3,1,−2, and on constants the displayed operator is zero. Its values are 6 at P, −4 at the three neighbors, and 1 elsewhere.

For this explicit integral f, the saturated lattice of the directed-edge plane over Z is

    Z v + Z z,     z=(w−v)/5.

All f values are 1 mod 5, so z is integral. Two opposite-orientation edge pairs of value types (6,−4) and (1,−4) give minors 20 and −15 in the columns (v,w). Every minor is a multiple of 5 because w≡v mod 5. Thus the gcd of the minors is exactly 5, proving the saturation (or divide those minors by 5 to see primitivity of (v,z)). The matrix in that global integral basis is [[2,−1],[10,−4]]. The cyclic companion lattice (v,Bv) has index **10**, splitting the factor 2 from the factor 5 in the graph's integral embedding.

## The genuine Hodge line at 2

Over Z_2 the graph's saturated basis can instead be (v,w); their Hodge-like mark is Z_2 v and the matrix is

    [ 0  −1 ]
    [ 2  −2 ].

On the elliptic side the smooth reduction at 2 has five points, so crystalline Frobenius phi satisfies phi²+2phi+2=0 on its rank-two integral lattice D. Take a primitive generator h of the Hodge line of the actual smooth lift. Crystalline/de Rham comparison identifies reduction modulo 2 with de Rham cohomology of the special fiber, where absolute Frobenius kills the differential representing h. Thus phi h is divisible by 2 in D. This uses the integral comparison, not an assumed identification of different rational flags; see [the integral crystalline/de Rham description](https://eprint.iacr.org/2022/1704.pdf#page=15) or the reduction of Frobenius on the de Rham complex.

Put w_E=phi h/2. The relation gives phi w_E=−h−2w_E. Hence w_E cannot be in the span of h modulo 2: phi h is zero there, while phi w_E reduces to −h. Consequently (h,w_E) is an integral basis, with exactly the graph matrix above. Sending v to h and w to w_E matches the primitive line and the divided Frobenius image. On **both** sides the cyclic basis has index 2 locally, so keeping just its rational matrix would hide the real integral lattice.

This holds simultaneously on the entire Petersen −2 band. Take the rank-four Z_2 eigenspace V of A; the projector (A−I)(A−3I)/15 is Z_2-integral. The span of functions (u,v)↦f(u)+g(v), f,g in V, is a saturated rank-eight directed-edge lattice. To check saturation reduce mod 2. If f(u)+g(v)=0 on every edge, then f takes the same value at vertices joined by a path of length two. The Petersen graph is connected and nonbipartite, so these even paths connect all vertices. Thus f and g are constant mod 2, and the nonzero constant is excluded by A f=0 mod 2 and the graph's odd degree. The reduction is injective; each reference eigenspace itself is saturated. The whole rank-eight block is therefore four copies of the same locally marked crystalline lattice (after choosing an integral basis of V).

## At 5: a genuine different mark, not the Hodge operator at 5

In the saturated global (v,z) basis, det(v,B^i v) for i=1,2,3,4 is 10,−20,20,0. Therefore the graph's marked line is fixed mod 5 but has exact projective period 4 mod 25 and at all greater depths. The determinant is a 5-adic unit, and B^4=−4I. This is a graph phase computation; it is not a comparison to crystalline Frobenius at the elliptic curve's prime 5.

The degree-two C5 is a useful control: with d−1=1 its golden adjacency modes have marked projective period 5. For the Petersen −2 band the exact local comparison is instead period 4, even though Petersen encodes disjoint pairs on the same five labels. Together with the [Clebsch Fourier pentagons](riemann_clebsch_petersen_pentagonal_contact_and_hodge_golden_defect_20261211.md), this separates three things that can coincide numerically but do not coincide as marked operators: pentagonal face/axis symmetry, a nonbacktracking transfer, and the Hodge Frobenius system. The next step toward a global construction would require gluing across distinct primes and comparing cohomological pairings or modifications; none of that is claimed here.


## Objectwise extension at other good primes, and the missing global datum

There is an explicit (p+1)-regular graph carrier for every integer trace a with |a|<p+1. For a>=0, take two equal even-size vertex clouds P_+,P_−, each with an internal a-regular graph. Pair the vertices of the two clouds and give each pair p+1−a fresh shared zero vertices. Each zero has two neighbors so far; complete the zero cloud with an internal (p−1)-regular graph. Choose the clouds large enough that these simple regular completions exist (a circulant with opposite edges when the degree is odd suffices). The function +1 on P_+, −1 on P_−, and 0 on the zero cloud has adjacency eigenvalue a. A boundary edge and its reverse give a unit minor in (v,w), so this is an integral normalized plane with matrix [[0,−1],[p,a]]. Negative traces come from the bipartite double cover, extending the eigenfunction with opposite signs on its two sheets. All Hasse traces at prime p satisfy this strict degree bound.

If p divides a, any elliptic Hodge lattice with that trace has the normalized saturated frame (h,phi h/p), by the same modulo-p argument as at 2. In the ordinary case the trace alone is not enough: the two Frobenius roots in Z_p have distinct residues and the lattice splits integrally in their eigenlines. A primitive Hodge vector has unit coordinate on the root-divisible-by-p line, and its coordinate on the unit-root line has depth m>=1. For a nonfixed Hodge line, the positive finite integer m is exactly v_p(det(h,phi h)), and it classifies the marked line up to integral unit rescalings of the eigenspaces.

The abstract graph plane can realize any such depth by changing its mark to h_n=v+p n w. In the normalized graph basis

    det(h_n,Bh_n)=p(1+a n+p n²).

When p does not divide a, the factor in parentheses has a simple p-adic root; integers n can be chosen to give every exact valuation of that factor. Since B kills the new mark mod p, the same eigenline classification applies. Thus marked integral carriers exist **objectwise** at every good prime of the level-11 curve, with its actual ordinary Hodge depth used as input. This is not a simultaneous comparison: neither a_p nor a graph built from it determines that Hodge depth, and choosing marks independently supplies no global compatibility or height bound.
