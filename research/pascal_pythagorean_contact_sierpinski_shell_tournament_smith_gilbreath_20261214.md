# A Pythagorean contact changes a Sierpiński matrix and the prime-wall read

**Exact discrete geometry, integral matrix theorem, and actual-prime replay.** The previous [shape-rank and Young gap certificates](https://github.com/eliottcassidy2000/math/blob/d34af82cceea3fd52df36f6146c05d0d49e4b220/research/fermat_gilbreath_pascal_geometry_exact_rank_and_young_cap_20261214.md) use lower ideals in a Pascal observer. The [geometry of phase-colored Pascal windows](https://github.com/eliottcassidy2000/math/blob/29a227c5699e45cb1f2e3036cfbc7bc905dc0f42/research/gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md) gives bulk arithmetic color frequencies. Here we look at a **shrinking outer shell** and find the exact first distinction between a circular cut and a square cut, including an integer rank/index change. This is a digital analogue of a lattice-point boundary problem, not an estimate for the ordinary Gauss circle discrepancy.

## One carrier, three different cuts

For M=2^s, use the d-dimensional no-carry set C_M: every coordinate is in [0,M−1] and each binary place occurs in at most one coordinate. Thus Σx_i≤M−1. The binary case is exactly the Pascal/Rule 90 mask 1_(x&y=0), or binom(x+y,x) mod 2. The digitwise rule is the binary case of [Fine's binomial congruence](https://doi.org/10.2307/2304500). There are (d+1)^s sites. In dimension two its staircase is the free-arc carrier of the fixed consecutive spine on vertices 0,…,M+1: the tile (x,y) is the arc between x and x+y+2. This uses the [archived staircase recursion](https://github.com/eliottcassidy2000/math/blob/7a8912d99e74e4e5bf85cfb0190ec435cbff4eec/05-knowledge/results/session222_tiling_recursions_20261107/README.md); the corresponding matrix entries need not preserve unmarked tournament isomorphism or Hamilton counts.

Let h be an integer with 1≤h<M/2 and set R=M−h and A=R−1. Compare the exterior of the **open** radius-R ball with the exterior of the cuboid [0,R)^d, both on C_M. The cuts agree **if and only if**

    (h+1)^2 < 2M.

To see sharpness, among vectors with coordinates ≤A and total sum ≤M−1, the greatest squared norm is A²+h². Moving a unit from the smaller to the larger coordinate increases the square sum until at most one nonzero coordinate is below A; because A≥h, the maximizing pattern is (A,h,0,…,0). It is feasible in the no-carry set: A=M−1−h is the bitwise complement of h. The inequality A²+h²<R² is exactly the displayed condition. If it fails, that same point lies inside the cuboid but outside the open ball. Coordinate stretching gives the equivalent statement for axis-aligned spheroids/ellipsoids on the correspondingly stretched digit lattice. It does not claim the same criterion for rotated or arbitrary ellipsoids on the original lattice.

Below contact, the ball shell consists of disjoint axial caps. In one cap, write its large coordinate as M−1−j for 0≤j<h; each 1-bit of j may be unused or assigned to one of the other axes. Thus the ball shell has d·Σ_(j<h)d^popcount(j) sites. In the simplex shell Σx_i≥M−h the no-carry sum M−1−j has s−popcount(j) free choices of owning axis, so its size is Σ_(j<h)d^(s−popcount(j)). For h=2^v these counts are respectively d(d+1)^v and d^(s−v)(d+1)^v. This exact shell separation is invisible in a fixed-shape bulk estimate.

## At first contact the integer matrix changes

At s=2m−1, h=2^m−1 (m≥2), equality first occurs. The off-axis contacts are permutations of (A,h,0,…,0) with A²+h²=(A+1)². In dimension two these are the two marked Pythagorean sites (A,h),(h,A); the legs are also the Euclid triple from consecutive parameters 2^(m−1), 2^(m−1)−1.

For the square carrier I={0,…,R−1}, the closed disk read on I keeps the full principal no-carry matrix B. Every such leading principal matrix is unimodular: if Z_(u,v)=1_(v⊆u) and D_(v,v)=(−1)^popcount(v), then B=ZDZᵀ. The prefix is a submask lower ideal, and inclusion–exclusion gives the factorization entrywise. Thus Z is integer unit triangular. This observer is not the weighted Smith block of the [archived binary seam](https://github.com/eliottcassidy2000/math/blob/7a8912d99e74e4e5bf85cfb0190ec435cbff4eec/05-knowledge/results/heraclitus_binary_seam_all_depth_smith_pascal_blocks_20261211.md); the present entries carry no extra powers of two.

The open disk deletes exactly (A,h) and (h,A) on I. In the inverse of B one has

    (B⁻¹)_(A,h)=0,   (B⁻¹)_(A,A)=(−1)^(m−1),   (B⁻¹)_(h,h)=1.

Indeed inverse entries sum (−1)^popcount(T) over common supersets T∈I, times (−1)^(popcount(row)+popcount(column)). The two contacts have union M−1>A, and A itself has no proper superset in I. The supersets of h in I are h+2^m k for 0≤k≤2^(m−1)−2; their signed sum equals 1 by taking all 2^(m−1) terms and removing the last. The rank-two determinant formula now gives det(open)/det(B)=1−(−1)^(m−1). If m is even, the new integer image has index 2 (one Smith factor 2, all others 1). If m is odd, the rational rank drops by exactly one: the corresponding two-dimensional update matrix has a one-dimensional kernel. For every m the mod-2 rank drops by one, even though both contacts share the same sum and are symmetric. Bareiss checks for M=8,32,128 give determinants −2,0,−2 and mod-2 ranks 4,24,112.

## The same two cells separate the actual wall from the arithmetic phase

In backward transport to true prime-wall depth M−1, a sign gate at forward time t and column y is eligible precisely when x=t+1 and x&y=0, as in the [exact dyadic shell read](https://github.com/eliottcassidy2000/math/blob/708fc641652e69685dbe8dfff31bbbb278fe566d/research/gilbreath_dyadic_wall_shell_rank_one_xor_per_scale_20261214.md). For a lift from mod 4 to mod 8 on the supplied lower chart, it contributes its negative-comparison bit only if the output is 2 mod 4. At depth 127 the contact radius is 113 and the two nonaxial sites have the following **actual consecutive-prime** parents:

| Site (t+1,y) | Left parent | Right parent | Height | Negative bit |
| --- | ---: | ---: | ---: | ---: |
| (112,15) | 2 | 0 | 2 | 1 |
| (15,112) | 0 | 2 | 2 | 0 |

Thus open versus closed contact changes the sign XOR by 1: dropping both circular-boundary marks flips the mod-8 reconstruction with the other chart information held fixed. The axial sites on this contact cannot contribute a mod-4 sign bit (time coordinate zero is not a gate; the left wall is odd). This is a genuine loss in an observer of the actual prime cone, not a new actual wall height.

The arithmetic Sierpiński-number colors see something different. Color a site by the exponent x+y for the [named Selfridge cover and its distinct Rule 90 clock](https://github.com/eliottcassidy2000/math/blob/7a8912d99e74e4e5bf85cfb0190ec435cbff4eec/research/sierpinski_78557_rule90_width36_clock_20261213.md). Both contacts have exponent M−1=127≡19 mod 36 and the same single named channel, prime 7. Along exponents 2^s−1 for s=2,…,7, the unique covering channel cycles through 73,7,19,7,37,7. For h=2^v below contact the exact d-dimensional shell phase polynomial is d·z^(M−h)∏_(i<v)(1+d·z^(2^i)) modulo z^36−1. This finite arithmetic phase statistic does **not** detect the unequal physical comparison signs of the contact pair. Sierpiński numbers are not being identified with the triangle.

Finite checks: 707,262 point/cut comparisons across dimensions 2–4 and side lengths 4–64; exact integer determinant and binary elimination at the three contacts above; and actual prime differences from prime 2 through depth 4095. At the strict axial cutoff M=128,h=8, there are 38 interior circle-shell gates versus 416 interior simplex-shell gates; 22 of the circle gates read a mod-4 lift sign and their XOR is 1. These identities sharply distinguish geometric truncations and exact observations. They do not bound true prime gaps or prove the left-edge conjecture.
