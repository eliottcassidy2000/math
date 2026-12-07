# The change of dimension: tiling spectra, the six-site blue anomaly, and six Pollock charts

The source bridges are the [Collatz/hexagon/three-to-five survey](../collatz_tree_tournament_sink_hex_20261116/HEX_PLATONIC.md), [why the inverse tree needs long connections](../collatz_hexagonal_growth_20261102/GEOMETRY.md), [the shared six-site blue edge](../metagraph_interacting_blocks_20261129/README.md), [the Platonic Berggren quotient](../platonic_fermat_berggren_overlap_20261206/README.md), and [the two-clock Pollock progress](../pollock_erdos50_20261207/README.md). We distinguish results on actual integers, periodic graphs, and finite labelled tournament charts.

## 1. Three planar tilings, two steps, and the six-site anomaly

On the degree-three honeycomb, with two sites per period, the Fourier adjacency block is
    H(k) = [[0, 1+exp(ik₁)+exp(ik₂)],
            [1+exp(−ik₁)+exp(−ik₂), 0]].
Its square restricts on each shore to 3I plus the degree-six triangular adjacency, because the three return choices produce 3 on the diagonal and each difference of two distinct neighbor directions gives one triangular edge. Equivalently the two bands are ±sqrt(3+2cos k₁+2cos k₂+2cos(k₁−k₂)). A first-neighbor bipartite step and the triangular same-shore step are genuinely different operators.

The square lattice is also bipartite, but on one shore its squared adjacency has diagonal 4, weight one at displacements ±2e₁ and ±2e₂, and weight two at ±e₁±e₂. It does not give the honeycomb two-step kernel. For the finite residue hexagon (Z/9)^× under multiplication by 2, the undirected adjacency A of the 6-cycle obeys A²|shore=2I+A(C₃): one literal three-cycle on each two-step shore. This gives an exact finite analogue for the 2-adic/3-adic clock. It is not a claim that integer Collatz is a nearest-neighbor honeycomb walk; the original inverse-tree capacity proof rules out that global unmarked replacement even with uniformly bounded routes.

At tournament order six the inherited blue triangles with third vertices of height 5 and 17 share the same 29–29 edge. Forget orientations and both triangle blocks have eigenvalues 2,−1,−1. Keep the open→closed arrows and the cyclic block has third trace 3 (eigenvalues 1,ω,ω²), while the transitively oriented block is nilpotent and has third trace 0. An undirected triangle statistic cannot distinguish these ordered returns. The two count-29 owners also differ by trading two pentagons for a disjoint pair of triangles. Their odd-cycle packing polynomials therefore differ by ±z(z−2). Reading at z=2 gives identical Hamiltonian counts; on z=2e^(iθ) the magnitude of the difference is 8|sin(θ/2)|. Thus the scalar measurement sits exactly at a frequency where the difference is invisible. This is an explicit spectral comparison, not a claim that a blue move is a honeycomb edge.

## 2. What dimension proves, and what it leaves open

For a regular tessellation with p sides per face and q faces around a vertex, the Euclidean threshold is (p−2)(q−2)=4. Its solutions are (3,6),(4,4),(6,3). Positive curvature replaces equality by <4 and forces precisely (3,3),(3,4),(4,3),(3,5),(5,3); the regular convex realizations are the five Platonic solids. Duality (p,q)↔(q,p) exhibits 1+2 on the boundary and 1+2+2 in the interior. This is a literal finite five, proved by a local inequality and existence of the solids. The known Fermat prime polygons and their [Berggren address map](../platonic_fermat_berggren_overlap_20261206/README.md) are a different five: the tree hits Fermat-number hypotenuses even when composite, so it cannot prove that there is no sixth Fermat prime.

For s-gonal numbers P_s(n)=(s−2)binom(n,2)+n, stacking layers gives
    Σ_(i=1..n) P_s(i)=(s−2)binom(n+1,3)+binom(n+1,2).
At s=3 this is the tetrahedral simplex number T(n)=binom(n+2,3). At s=4 it is the square pyramid; doubling that pyramid and counting the shared square once gives the octahedral number O(n)=2Σ_(i=1..n)i²−n²=(2n³+n)/3. This is the literal polygon-to-solid relation. Fermat–Cauchy's polygonal theorem is about covering integers by bounded **quadratic** sums. A layer sum gives a **cubic** operation, not a lift of the integer representation theorem. For example, the triangular square identity 8P₃(n)+1=(2n+1)² has no analogous quadratic right-hand side for T(n). The tetrahedral five-summand and the regular-solid five are not the same theorem. See [Pollock's original paper](https://doi.org/10.1098/rspl.1843.0223) and [Zarathustra Brady's octahedral result](https://arxiv.org/abs/1509.04316) for the historical and asymptotic scopes.

## 3. A new exact harmonic chart for Pollock's five-term problem

Write U(u)=(u³−u)/6, so u≥1 gives T(u−1). For the first four of five terms use the four-point Walsh coordinates
    (u₁,u₂,u₃,u₄)=(m+a+b+c,m+a−b−c,m−a+b−c,m−a−b+c).
Then
    Σ_i U(u_i)=4U(m)+2m(a²+b²+c²)+4abc.
This is a ternary quadratic norm plus a signed cubic interaction. The fifth term U(z) stays free. In the octahedral reading on x≥0 the corresponding four-term formula is 4O(m)+8m(a²+b²+c²)+16abc; the seven-term problem would allow three more terms, not one. Averaging the eight sign choices of a,b,c in additive characters keeps a cosine of the cubic term; weighting by the product of the signs gives its sine. These are complementary readings, not evidence that the sign can be ignored. Positivity of the four reconstructed coordinates must still be checked. The usual two symmetric pairs are a vanishing-interaction slice of this larger chart.

### Six residue charts, not five unless one forgets positivity

The inverse Walsh transform divides by four. Put r=4(m,a,b,c) mod 4. Integrality of u says that its Walsh transform is zero mod 4, which is equivalent to all four entries of r having the same parity and their sum vanishing mod 4. This gives 16 residue classes. Permuting the four terms fixes m and acts on (a,b,c) by all permutations and even numbers of sign flips: these are the 24 symmetries of the four sign triples with product +1. Consequently the 16 residues split into six orbits:
- r_m=0: zero or two axes equal to 2, sizes 1 and 3;
- r_m=2: one or three axes equal to 2, sizes 3 and 1;
- r_m=1 and r_m=3: one orbit of size 4 each.

Negating all inputs exchanges the last pair and fixes the other four orbit types. It gives **five** formal signed types, but negates U(u) and leaves the positive-integer problem. Using five charts by this symmetry would erase a necessary positivity guard. The case of six here counts programs for an integer lattice, not a sixth Platonic solid.

### Exact finite test; a sharper constructive target

Through N=6000 the six charts above cover respectively 5767, 5970, 5972, 5830, 5992 and 5990 positive targets. The two odd-mean charts alone cover all 6000 in union; neither alone does. The lattice chart with all four Walsh coordinates integral already misses N=2. The verified [replay](replay.js) enumerates residue patterns and uses sumset DP; this is not a completeness proof.

In fact the union of the odd-mean charts has a simpler equivalent description: **five shifted arguments u_i admit both parities**. One can choose the free fifth term so the sum of the other four arguments is odd iff the five arguments are not all of the same parity. That equivalence is exact and gives a sharper challenge: construct a five-term mixed-parity representation for each target, or find the first one that really needs a same-parity representation. It is not a known universal rule. A concrete neutral rewrite exists at total 140:
    U(5)+U(9)=U(7)+U(8)=140.
It changes an all-odd pair to mixed parity without changing the target. Such rewrites repair a useful local defect; the unresolved step is to force one at a prescribed arbitrary target or build an alternate center.

This extends the old program by retaining the cubic sign and the residue of the mean independently. Neither a genuine tiling harmonic identity nor the dimension-three curvature classification settles the arithmetic coverage problem.
