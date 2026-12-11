# Balanced honeycombs at maximum clearance need only linear area

[Coherent subdivision](https://github.com/eliottcassidy2000/math/blob/bea3d73e800e2952b4547bd40c6629f301a2e572/05-knowledge/results/hadamard_honeycomb_max_clearance_iterated_coherent_subdivision_20261211.md) gave area O(L^(log_2 3)) for balanced stretch L on dyadic lengths. Here the order drops to **Θ(L)**, for every sufficiently large integer L, without relaxing clearance. The construction keeps the standard two cubic vertices and three chains of L edges per cell. It uses a serpentine in a thin triangular-lattice corridor instead of iterating a local bend. No sharp linear coefficient is asserted.

## One induced serpent

Use e=(1,0), f=(1/2,√3/2), and physical horizontal coordinate x. Take integers m≥1, 200m≤d≤300m, 1000m≤W<1002m. Set A=250m, B=A+d, C=600m.

* Run east from (0,0) to x=A. Make 2m+1 horizontal shelves of length d, alternately east from A to B and west from B to A.
* Join successive shelves by two steps f then two steps f−e at the right, and by two steps f−e then two steps f at the left. Each connector raises the height by 2√3, and its ending x equals its starting x. The shelf centerlines have spacing 2√3. The last shelf runs east.
* Continue east along the last shelf's line to x=C. Now take 8m steps e−f down and right, reaching height 0 at x=C+4m. Finish east to (W,0).

All prescribed steps are unit. The path lies in the one-sided strip 0≤y≤4√3 m, and is unchanged from the straight segment outside the interval [A−1,C+4m] in x. Its length is W+2md+12m: the shelves add 2md over straight travel, the connectors add 8m, and the descent adds 8m steps while replacing only 4m horizontal steps.

This path is an induced subgraph of the triangular lattice. On any one segment the only unit pairs are successive sites. At each corner the forward directions differ by 60°, so nonzero steps on opposite sides of a corner give a distance at least √3. Within a single upturn the two nonconsecutive straight pieces not covered by this argument have vertical separation at least √3: the intervening diagonal piece has two steps. Across different upturns, opposite-side connectors are horizontally separated by d−2; same-side connectors lie in vertical slabs separated by at least 2√3. A connector can meet only its own two shelf levels within unit distance, and those contacts have already been checked; distinct horizontal shelves have gap at least 2√3. After dropping off the last shelf, the descent and final east run are beyond x=C, at least 50m horizontally from all earlier shelves and upturns. Their joins with the last shelf and with one another are the checked 60° corners; the final run is vertically far from the last shelf. The initial straight prefix merges with the first shelf and is also at least one shelf spacing below every unrelated left connector.

## Repeat on the honeycomb, and hit every large length

Start with the honeycomb of Euclidean edge length W, in the triangular mesh of spacing W. Orient its edges from one cubic bipartition class to the other. Replace each edge by the same serpent, rotated by a multiple of 120° to agree with its direction. The directions and all translated origins preserve the unit triangular lattice.

Distinct nonincident mesh edges have separation at least √3 W/2: a closest endpoint-to-segment distance is either a positive altitude of the W-mesh or an endpoint distance at least W; parallel edges obey the same bound. The strips of width 4√3 m therefore cannot produce a unit contact between replacements of nonincident edges. For incident edges, the original rays have angle 120°. Any moved point lies within 4√3 m of its original ray segment, at orthogonal projection distance at least min(A−1,W−C−4m) from its endpoints. On that interior interval the distance to any other ray incident to an endpoint is at least this minimum (the original ray points away from the other ray). Even subtracting two strip widths leaves a gap greater than 1. For unmoved points incident to the same cubic vertex, the first pair one step out on each ray is at distance √3, and subsequent distances are larger. Thus the full periodic graph is induced. Any nonedge distance between distinct triangular-lattice sites is at least √3 when unit contacts are excluded. The two fan contacts one step out at any cubic vertex attain √3, so the clearance is exactly maximal.

For a prescribed integer L set

    m=floor(√(L/500)),
    d=floor((L−1012m)/(2m)),
    W=L−2md−12m.

Then W is in [1000m,1002m), and d lies in [200m,300m] whenever m≥11, since 500m²≤L<500(m+1)². Each of the three oriented chains has precisely L steps. The unchanged translations have fundamental area (3√3/2)W²=O(L); there are 3L−1 centers. The lower bound Ω(L) holds for any periodic realization, by the area of the disjoint radius-1/2 disks in the period torus. Thus at maximum clearance, the optimal area order in the balanced family is exactly linear, including dyadic L.

I replayed the occupied cosets and all six potential contacts per site at L=50,000, 60,500, 60,501, 72,083 and 100,000 (the first also satisfies the construction's corridor inequalities). In each test the torus has 3L−1 sites and exactly the prescribed 3L edges. In lattice coordinates (u,v), the period basis is W(2,−1), W(1,1); to check cosets, use (u−v,u+2v) mod 3W.

## The same corridor is a universal substitution

Euler's seven-link substitution raises the natural question of arbitrary substitution lengths. The separation proof above uses only that the parent edges are in a triangular lattice and that at a shared endpoint their angle is at least 120°. In an induced triangle-free triangular-lattice graph, 60° would supply the third edge of a triangle. Thus after scaling the parent by the integer W, we may orient each edge arbitrarily and apply the same serpent rotated by a multiple of 60°. Even an isolated old vertex is safe: a mesh vertex not incident to a mesh edge is at distance at least √3 W/2 from it before the replacement. The result is the induced L-fold subdivision, for every L≥60,500. For a periodic parent the area multiplies by W²=O(L), preserving a chosen translation group by orienting its edge orbits consistently (or using the original bipartition on a color-preserving group). The assertion does not depend on repeating the substitution, so there is no loss in exponent from iterating a fixed small motif.
