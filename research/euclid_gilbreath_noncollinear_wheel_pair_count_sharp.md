# The exact noncollinear wheel-pair bound at one full horizontal bank

At an odd prime q, take exactly q cumulative offset sites, one at every x-coordinate. A successful pair (shear c, start residue t) is an omitted parallel line, as in [Riemann's unrestricted count](https://github.com/eliottcassidy2000/math/commit/c5c59659f75777e38e654d2c479989a860dc4989). For a noncollinear graph the minimum total number of successful pairs is **2q−3**, attained exactly by graphs with q−1 sites on an affine line. In contrast a full line has q−1 successes. Counting repairs by direction instead yields [the separate projective bound](https://github.com/eliottcassidy2000/math/commit/75003bd5d836ced8d221ac5a8e9380543b3d0270); its sharp Rédei example need not minimize the number of successful pairs.

Write d_c for the number of missing lines at slope c. Since there are q points, d_c also equals Σ_L (|L∩B|−1) over the occupied lines of that slope. Every unordered pair of points lies on one nonvertical line, since the horizontal coordinates are distinct. If the largest line contains a points, then on any occupied slope line with j≤a points we have binom(j,2)≤a(j−1)/2. Summing pair counts gives Σ_c d_c≥q(q−1)/a. If a≤q/2 this is strictly greater than 2q−3.

Otherwise choose a line L with a points. Its own direction contributes at least a−1 to Σ_c d_c. For every other direction, on each line through one of the a points of L, the deficit contribution counts all off-L points on that line, since the intersection point is already present. Every pair of one on-L and one off-L point is captured this way in its unique nonvertical direction. This yields

    Σ_c d_c ≥ a−1+a(q−a)
            = 2q−3 + (a−2)(q−1−a).

The rightmost correction is nonnegative and can vanish in this range only when a=q−1 (also for q=3). Conversely, when one point sits off a line with q−1 sites, the line direction has deficit q−2. There are exactly q−1 off-line/on-line pairs of distinct slopes, all nonvertical, and each such slope has one double point and no other collision. These contribute q−1. This is a characterization of the minimum pair count, not of the minimum number of distinct repair slopes.

As with the other shear inequalities, this measures modular admissibility before restricting to the dynamical entrance window, and does not claim occurrence of any tuple among consecutive primes.
