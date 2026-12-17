# A tournament tetrahedron can read the hidden MC3 return coordinate

This combines the archived [wedge–frieze–cycle-return dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/458f52ea27d27f6e8371b9407309e825eaf98dbf/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md), [commuting signed MC3 returns](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/mc3-all-anchors-signed-gluing-by-lcm-projectors.md), and the [tournament simplex–cuboid split](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/07-reflections/simplex-cuboid-duality.md). The new mark pins the entire overlap fiber, rather than just counting local choices.

## Square of masses, tetrahedron of arrows

Restrict a cycle carrier to lengths 1, p, q, pq for distinct primes p,q. Write M(i,j) for **length times multiplicity** at p^i q^j. The p-return deletes i and the q-return deletes j; after converting the reports to masses, the two returns read the column and row sums. Thus differences invisible to both are exactly tJ where J=[[1,-1],[-1,1]]. For two integral cycle carriers t is divisible by pq, since the (1,1) mass must be a multiple of pq. Conversely that divisibility suffices to preserve every mass lattice. Positivity cuts this progression to an interval.

Split four labeled vertices into an ordered pair (1,2) and an ordered pair (3,4). The four entries of M mark the crossing arcs 13,14,23,24. The other two tetrahedron edges carry signed nonzero weights A=p12 and B=p34. This is the old cuboid plus two simplex edges, now with a condition tying them together: the six edge labels are the minors of four rational 2-vectors iff

    det M = A B.

Necessity is the four-point Plücker relation. For sufficiency write the rows of M as (a,b),(c,d) and take v1=(1,0), v2=(0,A), v3=(-c/A,a), v4=(-d/A,b). The signs of the six nonzero determinants direct all six tournament edges. This is a rational rank-two frieze chart; it does not assert a positive periodic Conway–Coxeter frieze. The standard polygon flip interpretation of this identity is described in [Fomin's cluster algebra survey](https://pmc.ncbi.nlm.nih.gov/articles/PMC4103341/).

For any starting square M0 on the return fiber,

    det(M0+tJ) = det M0 + t sum(M0).

Hence one nonempty face fixes t exactly. Given a signed integral carrier for the two reports, compute t=(AB-det(M0))/sum(M0); accept only if t is a multiple of pq and the resulting entries satisfy the desired nonnegativity (strict positivity for four crossing arrows). In particular the set of reachable signed products on the integral fiber is an interval in one residue class modulo pq times total mass. Distinct products may give the same sign pattern. Conversely signs alone cannot see this lattice: with p=2,q=3 and M0 constantly 12, t=6 gives [[18,6],[6,18]] and det=288. A product of 1 has a strictly positive rational solution but no cycle carrier, with every arc pointing in precisely the same direction as for the product 288 when both internal marks are positive.

## Any number of prime axes: an exact simultaneous mark test

For d distinct primes set L to their product. Use only squarefree lengths s_x=product(p_i^x_i), x in {0,1}^d, and report the returns at the individual p_i. Again each mass report is a coordinate sum. Differences preserving them all satisfy D(x xor e_i)=-D(x) for every i, so D(x)=t(-1)^|x|. The integral lattice is t in L Z by the all-ones corner, with converse because each s_x divides L. Each two-dimensional coordinate face has, in its own increasing row and column orders, perturbation epsilon*t*J, where epsilon is the parity sign of its fixed outside bits. Hence on that face

    det M_F(t) = det M_F(0) + epsilon * t * sum(M_F(0)).

For any supplied signed integral lift of the reports, every nonzero-mass marked face must request the same t, all zero-mass faces must match their unchanged determinant, and t must pass the single lattice and positivity check. These conditions are sufficient on this box with separately named internal edge marks. They do not assert that the separate tetrahedra assemble into one global rank-two representation on shared vertices.

Example: the 2×2×2 box on primes 2,3,5 with base mass 60 at all eight cells. Fix the third coordinate first to 0 and then to 1. The determinant pair is (240t,-240t). With strict positivity, the possible t are -30,0,30. Thus +7200 is attainable on either face separately with unchanged returns and strictly positive cells, but cannot occur on both. Each positive request is a six-edge frieze mark (e.g. A=60,B=120), not an arbitrary programming predicate. This is the smallest dimension with opposite parallel square faces. It exhibits missing *shared-coordinate agreement*, even with all returns and each isolated six-edge mark consistent.

Check: independently enumerated p,q from {2,3,5}, p≠q, multiplicities 0..5, and t=k pq for -4≤k≤4 (69,984 exact signed checks of both invariant margins and the determinant slope). The example's determinant pairs are (-7200,7200), (0,0), (7200,-7200).

## Transfer limit for Mondrian

An actual rectangular 2×2 grid of areas has mass entries w_i h_j, hence zero determinant. The same affine test finds the **only** possible zero-determinant sheet of this local MC3 fiber when the face has positive mass. But a determinant check does not construct a geometric seam or even establish a permissible local perfect-Mondrian tile set: four equal areas in a genuine 2×2 grid force both widths equal and both heights equal, so all four rectangles are congruent. A global reduction would need a gadget outside this rigid grid and a way to transport its hidden coordinate through actual seams. Neither general positive MC3 nor P versus NP is settled by this calculation.

[MC3 source: Bridoux–Crespelle–Phan–Richard](https://arxiv.org/abs/2504.11943). The single-prime power returns here are the section maps behind cycle products, not arbitrary succinct cycle-division inputs.
