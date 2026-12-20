# Exact joint carry-failure law for the two Gilbreath parabola shapes

The [two-pattern classification](https://github.com/eliottcassidy2000/math/commit/d5c3fded141ae21ea30abd9598a80b81e684cea1) identifies the only residual collisions in the four-point parabola chart. For a uniformly selected origin and stride for which all five positions t,t+d,…,t+4d are in the chart, the two carry failures have limiting probabilities **8/27** and **5/12**; both fail with probability **13/108**. The carry indicators therefore have limiting covariance **−1/324**. These are counts in the integer parameter chart, before any prime selection.

## The three residues become uniform in a cube

For primes q≡7 (mod 120), put R_i=[(t+id)²]_q, with 0≤t and d≥1 and t+4d<q/16. The normalized vector (R_0,R_1,R_2)/q becomes uniform on the real unit cube as q→∞ in the stated prime class. Here is a direct Fourier check. A nonzero fixed integral character of the three residues produces a quadratic form At²+Btd+Cd² modulo q, with at least one coefficient nonzero for large q because the coefficient map has determinant 4. If A≠0, sum first over t: any incomplete quadratic sum over an interval is O(√q log q) by completing the interval and using the quadratic Gauss-sum bound. Summing over d gives O(q^(3/2)log q). If A=0 and B≠0, the varying t interval is bounded by the usual geometric-sum estimate min(q,1/(2||Bd/q||)); summing over d gives O(q log q). If only C≠0, the t count is a monotone linear stair of size and variation O(q), so partial summation with the incomplete quadratic bound gives O(q^(3/2)log q). The number of (t,d) is of order q². Trigonometric approximation gives equidistribution, and the polytope boundaries used below have measure zero.

## The carry volumes

For the AP shape {0,1,2,3} the integer stencil vanishes exactly when x+3(y−z) belongs to [0,1), with (x,z,y) the first three normalized residues. For the second shape {0,1,3,4}, use its first three residues (R_0,R_1,R_3)/q; those are also uniformly distributed since the analogous coefficient map has nonzero determinant. Its cut is x+2(y−z) in [0,1). A difference of two independent uniforms has density 1−|u|. Thus the probability for factor j is

    2 ∫_0^(1/j) (1−u)(1−j u) du = 1/j−1/(3j²).

For the *joint* comparison keep (x,z,y) from positions 0,1,2 and put a=x+3(y−z). On the AP success event R_3/q=a, so the other stencil vanishes if and only if x+2a−2z lies in [0,1). The combined region has 0≤x,a≤1 and

    max(0,(x−a)/3,a+x/2−1/2) ≤ z ≤ min(1,1+(x−a)/3,a+x/2),

with Jacobian 1/3. For exact rational replay, on the (x,a) unit square choose one active lower plane and one active upper plane. Clip by their dominance inequalities and by upper≥lower. On each surviving polygon integrate the affine height by triangulating and averaging its three values at each triangle's vertices. Including the Jacobian 1/3, the nonzero entries indexed by active lower and upper planes (in the order displayed, indexed 0,1,2) are

    (0,2):1/108, (1,2):5/216, (2,0):1/108,
    (2,1):5/216, (2,2):1/18.

They sum to 13/108. The full table in order neither, only {0,1,3,4}, only {0,1,2,3}, both is (44,32,19,13)/108. The covariance calculation subtracts (8/27)(5/12), giving −1/324, not an independence law.

Direct integer replay at q=153607 gives counts (4,755,989; 3,319,375; 1,966,250; 1,475,986) in the same order. To reproduce the replay, loop over t≥0,d≥1 with t+4d<q/16 and compute the two exact integer stencils on the reduced square residues. The finite replay is not used in the limit theorem. These are chart collision probabilities, not densities on a chosen sparse host or on actual consecutive primes, and do not address the leading prime-2 wall.