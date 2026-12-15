# Four Berggren ports: exact dyadic separation, Fermat rungs, and where Moore differs

The [archived three-to-five duality](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) treats Berggren leg-swap and literal regular maps. The [Fermat–Bott archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_bott_simplex_pollock_20261209.md) uses the number of primitive hypotenuse addresses. Here the parent and its three children really form a four-port tetrahedron: each edge records its exact first distinguishing binary digit. There is an unbounded delay even on the elementary Fermat addresses, irrespective of primality.

## A 2+2 tetrahedral split at every primitive triple

For coprime m>n>0 of opposite parity let P=T(m,n), where T(m,n)=(m²−n²,2mn,m²+n²). The [Berggren tree](https://www.sciencedirect.com/science/article/pii/S0022314X1730344X) has the three children A=T(2m−n,m), B=T(2m+n,m), C=T(m+2n,n). For two ports U,V let d(U,V) be the smallest 2-adic valuation among their three coordinate differences. Thus d is the largest exponent k at which the ports still agree mod 2^k.

    edge             d
    P–C              2+v₂(n)
    A–B              2+v₂(m)+v₂(n)
    all cross edges  1

Indeed C−P=(4n(m+n),4n²,4n(m+n)), and B−A=(8mn,4mn,8mn). The first coordinate of A and B differs from that of P by 2 mod 4: for A the difference is 2(c−b), where T(m,n)=(a,b,c); for B it is 2(c+b). Here c is odd and b is even. Since C and P agree mod 4, all four cross edges have the same valuation. Every port has the same parity, but precisely two pairs remain mod 4. The first separating modulus inside each pair is 2^(d+1). If n is odd, the parent and C separate at mod 8 and A and B separate strictly later. If n is even, both pairs separate on the same later digit. At the root (m,n)=(2,1), the moduli are 8 and 16.

This is a genuine tetrahedron of comparison marks, not the local adjacency of the tree: the rooted family is a three-edge star, and every nonroot node in the full tree has **four** incident edges (one back, three forward). A degree-two Moore cycle has one outgoing route after excluding the back edge; a cubic Moore graph has two. Neither is the ternary Berggren tree.

## Fermat rungs and two differently weighted Rule 90 kernels

For every j≥1, the canonical Fermat address is n=1, m=2^(2^(j−1)), with hypotenuse F_j=m²+1. The P–C port separates mod 8 on every rung, whereas A–B first separates modulo 2^(3+2^(j−1)). For F_1,…,F_5 these moduli are 16, 32, 128, 2048, 524288. In particular the next rung retains exactly the same separation law even though F_5 is composite. F_0=3 has no primitive hypotenuse address (a primitive hypotenuse is 1 mod 4). This local port clock cannot select the five known Fermat primes; the archive's **global number of addresses** is a different observable.

For another exact comparison, on an infinite line let R be the [Rule 90 polynomial](https://content.wolfram.com/sw-publications/2020/07/algebraic-properties-cellular-automata.pdf#page=6), acting integrally by R=X+X⁻¹. Weighted stencils 3R and 5R have the same mod-2 shadow. At t>0 their impulses first differ modulo 2^(w+1), where

    w = v₂(5^t−3^t) = 1 for odd t, and 3+v₂(t) for even t.

The factorization ((5R)^t−(3R)^t)=(5^t−3^t)R^t and the unit endpoint of the unwrapped Pascal row reduce this to the elementary 2-adic lifting formula. At t=m on the canonical Fermat rung, the weighted stencils agree for exactly one digit longer than the A–B child pair: depths 3+v₂(m) versus 2+v₂(m). The equality of their growing parts is a precise valuation comparison; it is not a conjugacy of operators.

## Moore and flat versus Platonic are literal but different

For a diameter-two Moore graph of degree d and adjacency D, the walk identity is D²+D=(d−1)I+J: neighbors have no common neighbor and nonneighbors have one. For degree two use C5; for degree three use Petersen. The diagonal term flips parity from d=2 to d=3. Thus 3 and 5 being the same scalar in a Boolean stencil does **not** identify the Moore walk stencils. C3 is a separate diameter-one degree-two Moore point. In the radius-two comparison C5 occurs as a literal pentagonal face boundary of the dodecahedron and of the projective Petersen map obtained by identifying antipodes ([graph model](https://link.springer.com/article/10.1007/s10801-023-01282-y); [archived cellular construction](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/research/platonic-flat-grid-refinement-and-petersen-curvature-defects.md)). The dimension, wrapping and port conditions are different in these models.

At a regular map with face size p and valence q, the vertex angular deficit is 2π−q(1−2/p)π. Zero yields the three actual Euclidean tilings {3,6}, {4,4}, {6,3}; positive yields the five spherical Platonic maps. The degree-three column is {3,3}, {4,3}, {5,3}, with the hexagonal tiling {6,3} exactly at the flat boundary. The dual triangular refinements have exceptional valences 3, 4, 5 on genuinely flat patches, not three different odd weights on a fixed stencil. A useful next test is to add a single carried port bit to a parity experiment and see whether it reads the second paired split; the replay shows why no fixed common dyadic depth reads it on all Fermat rungs.

Replay: enumerated coprime opposite-parity m≤256 and checked all six edge valuations for 13,332 parents. Also used exact integers for 256 weighted impulse depth valuations. No claim about a further Fermat prime or actual Gilbreath heights.
