# Three independent sheet switches: a Zeckendorf–Ferrers cube on the Hodge side

The thread's splitting-line proof gives the full *joint coordinate-and-node* saturation quotient (Z/2)^3. Its one-zero move is actually one edge of a full three-cube. The corresponding cube in the prior Zeckendorf work is the squarefree slice of the split-prime Ferrers exponent box. There is also an integral consequence: the subgroup spanned by the pullback of a line and the three marked positive coordinate curves is primitive, by four explicit types of dual test.

Sources: [determinant-cover splitting test and its marked deformation space](https://github.com/eliottcassidy2000/math/blob/6674c84c4755d4d10b42a69d128f5bc8fa1a793e/research/eight-plane-det-cover-complete-saturation-by-splitting-test-line.md); [Zeckendorf–Ferrers golden norm fibers](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md).

## Geometry: do the switches independently

On the conic Q over the test line L, write G for the Klein four relative-sign group. Its three involutions h_i have the three fixed pairs E_i over the coordinate endpoints. Choose three marked zeros a_i of the X sextic restriction in distinct free G-orbits; choose the other nine as in the splitting test. For each i use a coordinate z_i on Q in which h_i sends z_i to -z_i and has fixed pair {0,infinity}. The zero switch is multiplication by the rational function r_i=(z_i+z_i(a_i))/(z_i-z_i(a_i)). For an arbitrary subset I use product r_I of these functions. The factors move distinct zeros independently and create no repeated roots. Each factor has full G-norm 1 by cancelling under h_i; so the two branch norms still agree on L after any subset of switches.

The half-norm ratio at E_j is the product of r_I at its two points. For i=j the product for r_i is -1; for i≠j, h_i exchanges E_j, giving product +1. The endpoint signs of the lift w=D_X are therefore exactly (-1)^{1_{j in I}}. Each subset admits extensions in the same connected marked deformation open: the restrictions still have simple zeros in distinct free orbits in each family and avoid the fixed points; the sextic extensions vary by Q times independently chosen quartics, so the same value and jet argument in the cited proof applies unchanged. In particular the tests need not all be curves on one complex fiber. Their integral classes can each be transported back to the pinned fiber, where H and the three C_j^+ remain marked.

For hH+sum c_j C_j^+, the pairing with the test indexed by I is h+sum_{j not in I}c_j. The all-negative lift reads h alone. The lift with only endpoint j positive, minus the all-negative test class, reads c_j alone. These four integral linear functionals split the inclusion of the rank-four subgroup over Z. Consequently any actual saturation enlargement in the larger joint lattice requires information beyond this subgroup; in particular the three even glues are not contradicted. This is about integral cohomology of the determinant cover, not a residue certificate on the fourfold.

## Arithmetic: the marked squarefree slice

For three distinct split primes p_i, the previously proved golden-norm classification identifies the canonical norm -p_0 p_1 p_2 seeds with the eight orientations of the three prime ideals. A single conjugate-ideal swap changes one coordinate and preserves the rational norm. Global conjugation complements the three coordinates, like exchanging the two lifts of the line. Normalizing the generator to a canonical seed does not change its ideal. After marking the axes and the initially positive choices, both constructions are torsors for (Z/2)^3 with the same total-complement involution. This is an equivariant dictionary for the marked finite fibers, not a correspondence of the ambient surfaces, nor a claim about the geometric intersection form on all seeds.

For example with primes (11,19,29), take the increasing pairs of roots of X²-X-1 modulo each prime: (4,8),(5,15),(6,24). The bit records which root makes n-B phi vanish modulo that prime. Exact canonical seed pairs (n,B) for norm -6061, in order 000 to 111, are:
```
9444 5837
6253 3865
5685 3514
9855 6091
4871 3011
8444 5219
7677 4745
5083 3142
```
These are obtained by greedily decomposing 1 ≤ n < 2·6061 into Fibonacci tiles, requiring least occupied index 2, and evaluating n²−nB−B². The arithmetic norm alone sees one value; the labels recover the whole cube. The larger archived box for p²qr has a three-position row and is not this binary cube. The precise bridge is the independent norm-preserving switch, not a coincidence of the number of cells.
