# After the first pants: diamond rings, graph Jacobians, and Pascal marks

The [first shifted-strip branch](https://github.com/eliottcassidy2000/math/commit/367523cd9d07a220d2643b249b357ba349dbabd3) makes a theta graph at the first doubled height phase. Here is the whole interval before *adjacent* duplicated phases can interact. The result gives exact topology, integral torsion, and individual Pascal reads. It is about permitted heights, not a claim about which walks actual primes realize.

## Every component is a necklace of diamonds and single edges

Let 0<a<b, m=a+b, g=gcd(a,b), q=m/g, and choose cap B=m+r with 0≤r<a. Heights are 0,...,B and permitted edge lengths are a,b. The base graph on 0,...,m−1 is g copies of C_q (steps ±a modulo m). The vertices m,...,m+r duplicate phases 0,...,r, and the lift of phase x has exactly the two old neighbors x+a,x+b. Indeed for x≤r<a, the two subtractive neighbors of m+x are x+b,x+a below m, while the two additive neighbors exceed B. No two clone phases are adjacent in the base: both their ordinary separation and complementary separation avoid a,b, since their ordinary separation is <a.

In a component with s doubled phases, replace the two-edge route through each such phase by a diamond, two parallel length-two paths. Keep all other edges. The doubled phases are independent in C_q, so these diamonds have disjoint edges but can share connector vertices. There are s local squares and 2^s winding simple cycles, each of length q. These are all simple cycles: any simple cycle that goes beyond one diamond must tour the full connector ring. The graph is planar and its planar ribbon thickening has s+2 boundary circles. Its ordinary cycle lattice is free of rank s+1. The finite torsion below is a graph Jacobian invariant, not torsion in homology of that planar surface.

## The graph Jacobian and number of trees

Write C_n for a cyclic group of order n. The exact critical group is
```
s=0:                         C_q
s≥1, q odd:                  C_4^(s−1) × C_(4(q−s))
s=1, q even:                 C_2 × C_(2(q−1))
s≥2, q even:                 C_2² × C_4^(s−2) × C_(4(q−s)).
```
In every case the number of spanning trees is 4^s(q−s). To see this integrally, choose the original winding cycle and the oriented local square at each duplicated phase. They form an integer basis: delete one new branch edge per square to get the old cycle with pendant edges, then break a remaining cycle edge to obtain a spanning tree. The Gram matrix in this basis is the arrowhead with first diagonal entry q, other diagonal entries 4, and off-diagonal entries 2 between the winding cycle and each square (choose compatible signs). Its cokernel is the graph Jacobian via the [integral flow-lattice theorem](https://archive.numdam.org/articles/10.24033/bsmf.2303/).

For s=1 the 2-by-2 Smith form is immediate. For s≥2, replace the square variables x_i by x_1 and y_i=x_i−x_1. The relations are 2c+4x_1=0, 4y_i=0, and qc+2s x_1+2 sum y_i=0. Use sum y_i as one primitive basis variable among the y_i; split off s−2 copies of C_4. The remaining 3-by-3 block has entry gcd gcd(q,2), two-minor gcd 4 (one minor is −4, all are multiples of 4), and determinant 16(q−s). This is the displayed Smith form. Independently checked all 1,449 component tree counts from reduced graph Laplacians with 1≤a≤10, a<b≤20, 0≤r<a.

## Why winding does not see the individual switches

Each two-edge branch of a diamond has exactly one b-edge and one a-edge, in opposite order between the branches. Across a local square there are exactly two b-edges. Any once-winding route therefore has the same long-edge count a/g; the parity mark vanishes on all the new local cycles. Nevertheless a Lucas read distinguishes a particular branch exactly when it selects one, but not both, of that diamond's time slots. For several fixed reads, put this difference of two slot coefficients in a matrix (rows are reads, columns are branch choices). Its rank gives the exact number of independent branch bits observed. For a single nonzero such functional, precisely half the routes give each answer; a zero functional is constant. This preserves the marked local contrast that a winding number erases.

For (a,b,B)=(2,3,6), the height graph is a pentagon with two independent diamonds. It has four pentagons, two squares, a four-boundary planar thickening, and critical group C_4×C_12 (48 trees). Follow the route `2,4,{1|6},3,{0|5},2`. Its four long-edge tapes are 01010, 01001, 00110, 00101; long-step count two in all. The order-two Lucas read on the first three marks sees the first branch; the order-four apex on all five marks sees the second. This is a literal pair of marked readouts on the same winding class.

At B=m+a, neighboring duplicated phases can appear, so the isolated-diamond Smith calculation stops. The [independent all-cap cylinder construction](https://github.com/eliottcassidy2000/math/commit/d55c6dce6f12ef21ddbe139acae95bba79e4981e) preserves planarity past that point. In the cylinder, adjacent phase columns u<v have same-level edges and diagonals from the higher lift of u to the lower lift of v. With all q phases present, the layers have counts n_u≥n_v with difference at most one. Their interface has n_v same-level edges and n_u−1 diagonals, so summing interfaces gives E=2V−q, confirming the boundary increment. The integer voltage equation also extends to every height cap: each closed projected walk has Σ ε=q times winding and actual increments sum to zero, so long-mark parity is still (a/g)·winding mod 2. Tracking the *prime residue* is separate from this parity character because a traversed edge and its backtrack advance the prime labels in the same positive direction.
