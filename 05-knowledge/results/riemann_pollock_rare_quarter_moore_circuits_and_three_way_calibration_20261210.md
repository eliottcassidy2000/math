# The scarce quarter-power: a Moore circuit test and a three-way arithmetic calibration

For d=2^a, a≥4, the exceptional address B=−2^(d/4) has the same prime-hit density as the negative half-powers. It can even be substituted for a fresh negative half-power in **every** Hall cut made solely of scarce addresses. But there is a genuine three-way test outside this subfamily: every one- and two-address marginal of the test agrees, yet the three-way intersections differ by 1/(8d). On a graphic scarce bank this same hidden-coordinate question gives a 4→6 cycle test from the triangular prism to Petersen, with the square and hexagonal tilings supplying the two actual witness lengths.

Use the [signed half-power model](gauss_even_power_universal_and_signed_halfpower_banks_20261210.md), keeping the cyclotomic color split. For the arithmetic scope, this is a local prime-supply calculation in the Pollock model, not a count of integer representations. See [Roquette's Kummer-theoretic account of Grunwald–Wang](https://www.mathi.uni-heidelberg.de/~roquette/grunwald.pdf) for context on the classical universal exception; the present comparison is at the scarce end.

## A marked affine bank

Write t=v_2(p−1), excluding the finitely many ramified primes. The two deep colors t=a and t≥a+1 have equal density 1/d. Within either one, let f be the uniform binary functional on the positive rational squareclasses modulo the class of 2, and let b be 1 on t=a and 0 on t≥a+1. Then −C^(d/2) is hit exactly when f(C)=b. No negative half-power is hit at t<a.

The special quarter-power B is also absent at t<a. When t≤a−2, the negative sign valuation is below that of the positive radicand term. When t=a−1 it would require the Kummer coordinate of 2 to be odd, whereas p≡1 mod 8 forces it even. On the two deep colors take the translation z of the radical 2^(1/8) modulo 8, so z is even. The test for B asks z/2=b mod 2. This binary coordinate is uniform independently of f in each color. Indeed over F=Q(ζ_(2d)), the radical 2^(1/8) generates a cyclic extension of degree four: its fourth power √2 is in F, but its square 2^(1/4) cannot belong to an abelian extension of Q because the real field it generates is not normal. The extension is unramified away from 2. The quadratic classes of independent odd primes stay independent after adjoining that radical, by their odd prime valuations; equivalently this is the product Kummer translation group over F. Chebotarev gives uniform cosets on each color, and the divisibility conditions on z used here are conjugacy invariant.

For a nonempty cut of such addresses, associate each negative half-power to (class C,1), and B to (e_*,1) for a new independent coordinate e_*. The event that every requested address misses is the simultaneous affine reading 1 on these augmented vectors. It is consistent: take f=0 and b=1 (including the fresh bit 0). The conditional missed fraction is therefore 2^(−R) where R is the rank of the augmented vectors. On the all-prime scale the supply is exactly

    (2/d) (1−2^(−R)).                                        (1)

This is another form of the signed half-power decoder, now with the extra quarter-power bit. Copies of any one address modulo rational d-th powers change the demand but not R.

## A three-way test that no pair can replace

Take an odd rational prime q (e.g. 3) and the following four addresses:

    B = −2^(d/4),       C = −q^(d/2),
    A = −1,            P = +2^(d/8).

Compare the three hit indicators for (A,P,B) to those for (A,P,C). Inside the two deep colors, A is hit exactly at t≥a+1, and P is hit exactly if z=0 mod 8. The test for C is f(q)=b. On t=a, B requires z=2 mod 4, hence cannot coexist with P. On t≥a+1 it requires z=0 mod 4, hence is automatic when P hits. Thus

| marginal | with B | with C |
|---|---:|---:|
| third address alone | 1/d | 1/d |
| third ∩ A | 1/(2d) | 1/(2d) |
| third ∩ P | 1/(4d) | 1/(4d) |
| third ∩ A ∩ P | 1/(4d) | 1/(8d) |

Since A and P themselves are unchanged, these are equal **full laws of all proper subsets** of the three indicators. The union of the three hit banks differs by 1/(8d), by inclusion-exclusion. The use of P outside the scarce family is essential to this readout: it sees a deeper bit of the actual radical of 2. The anchor A keeps the cyclotomic color rather than averaging it away. This is the arithmetic counterpart of the distinction between coordinates and higher interactions in the [Ferrers diagonal hierarchy](slack_seminar_ferrers_grassmann_moment_sharp_diagonal_20261210.md), not an equivalence of those two models.

## The geometric substitute test

Assign independent odd prime classes to the vertices of a graph, and assign the negative half-power of their product to an edge. Each augmented vector is (e_x+e_y,1). For an edge subset J its rank is the graphic rank r(J)=|V|−components, plus 1 if and only if J contains an odd cycle. Equivalently a nonzero vector dependence is an even-sized Eulerian subgraph: every vertex has even degree, and the last coordinate records the number of edges mod 2. Both statements follow by summing the columns; an odd cycle is exactly what makes the last row independent of the incidence rows. Ordinary graphic Kummer banks in the [square-prime geometric test](riemann_pollock_graphic_hall_moore_tiling_transition_20261210.md) detect a single odd cycle differently. Here the first parity coordinate absorbs it.

**Substitute a single prescribed edge address by B.** Its new column has a fresh coordinate. For any J containing that edge, (1) changes if and only if the old vector of that edge was in the span of the others. The smallest witnessing cut containing that edge is consequently the shortest even-cardinality Eulerian subgraph containing it, not the shortest cycle of either parity. On a single triangular cell or pentagonal face there is no detecting cut. A square cell and a hexagonal cell are detecting cuts of sizes four and six; no proper subcut there is detecting.

On the triangular prism each edge lies on a side square, so every substituted edge has a smallest witness of size 4. Petersen has girth five, has a six-cycle, and is edge-transitive (in the disjoint-duad model the five labels act transitively on unordered pairs of disjoint duads). An explicit six-cycle uses two spokes, one inner edge of the pentagram, and the length-three arc of the outer pentagon. No even Eulerian subgraph can have fewer than six edges: if it is not one even cycle, decomposition into edge-disjoint cycles costs at least twice the girth. Thus the geometric 3→5 transition in shortest odd loops gives **4→6** for first detection; the square and hexagonal faces of the planar tilings are the literal even controls.

For the five Platonic edge boards, the first tests are sizes 4,4,4,8,4 for tetrahedron, cube, octahedron, dodecahedron and icosahedron. For the solids with triangular faces, the perimeter of two adjacent faces supplies a square graph cycle; the cube has its own squares. The dodecahedron has girth five and its first even cycle has length eight. One check uses the usual G(10,2) drawing. A simple even cycle of length less than eight uses no spokes, or two spokes: a matching cannot supply four spokes without at least four ring edges between them. No-spoke cycles are length 5 or 10. With two spokes the inner path stays in one pentagon, so the outer path has even length. A possible short even cycle would require inner and outer paths both of length 2, but their index differences are ±4 and ±2 modulo 10, incompatible. Paths of lengths 2 inner and 4 outer do give the eight-cycle. Edge-transitivity then supplies a smallest witness through each edge. At the first detecting cut of size L, its old rank is L−1 and its new rank L; the all-prime supply gain is exactly 2^(1−L)/d. In particular the 4→6 transition divides that first gain by four.

## Weighted spoke comparison

One can also retain the three orbit weights u,v,w of the square-prime graph result, without any substitution. On G(n,k), gcd(n,k)=1, the residual graph on the missed-spoke bank is obtained by writing y_i=x_i+1+b. The two ring differences are unchanged, and the color bit b remains uniform. Define τ_n=1−2^(−n) for odd n and τ_n=1−2^(−(n−1)) for even n. Conditional on the rare universe, spokes have supply S=1−2^(−n), and their missed bank supplies 2^(−n)τ_n more when the rings enter. Consequently the threshold for the spokes alone to be the first fairness tier is

    v/(u+w) > (2^n−1)/τ_n.

Here is why no other cut intervenes at or above the threshold. A proper subset of j<n edges of any one orbit is a forest and supplies 1−2^(−j)>j/n. This bounds any cut with no full orbit by its demand fraction. For cuts containing the spokes, apply the same bound after contraction, and a whole remaining ring already reaches τ_n. For a cut with a full ring but at most n−1 spokes, supply ≥τ_n and demand ≤(n−1)v+n(u+w); its ratio is strictly above the spoke ratio at the threshold and thereafter. Substitution reduces the strict inequality to 2^n[nτ_n−(n−1)S]>nτ_n (for odd n τ_n=S; for even n use 2^n−n−1>nτ_n). Below the threshold the full cut beats the spokes, and at equality the full cut is the largest tight minimizer. Once the spokes go first, the two rings freeze together by the conditional bound just given.

Thus the odd spoke thresholds become **8** on G(3,1) and **32** on G(5,2), compared to 7 and 31 in the square-prime bank. The square and hexagonal prisms keep 120/7 and 2016/31. Multiply the normalized supply rates by 2/d on the all-prime scale, and then by 5 for Pollock exponents. These numerical changes come from retaining the color bit, not from claiming a common matrix for distinct crystalline operations.

Replay: 16,692 literal finite-field root tests at primes ≤200,000 and d∈{16,32,64,128} matched the deep-color decoder. For d=16 the finite counts in A∩P were 266 primes, all hit by B and 128 hit by C with q=3. Enumerated even cycles through the prism, Petersen and dodecahedral edge orbits; their shortest lengths agreed with the arguments above (4/6/8). Next distinguish a deeper radical by the smallest number of external addresses whose *joint* hit law breaks its independent-bit simulation.
