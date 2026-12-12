# Exact pointwise Wasserstein accuracy of a finite folded schedule

The [pointwise derivative-norm bound](https://github.com/eliottcassidy2000/abstract-structures/commit/0735c391713b16b076f969ea7069d35137221b56) has a related but different transport version. Let a symmetric shift measure on the circle of circumference two have at most N atoms before folding. From a point x in [0,1], let its folded row be the law of F(x+S). For any real p≥1,
```
min over such shift laws  sup_(x∈[0,1]) W_p(row_x, uniform [0,1])
       = 1 / [N (p+1)^(1/p)].
```
For p=∞ this becomes 1/N. In particular at p=1 this is the exact worst mean error over all pointwise probes of Lipschitz constant one. Do not conflate it with the derivative-in-L² norm: the two agree neither in norm nor in constant.

## Lower bound at the fold

At x=0, interior folded atoms come in opposite pairs upstairs. If m distinct folded atoms are interior and e are endpoints, then 2m+e≤N. For monotone optimal transport on the line, a folded atom with mass w draws from one interval of length w in the uniform source. An interior atom cannot have smaller contribution to W_p^p than w^(p+1)/(2^p(p+1)), the integral around its interval's midpoint. An endpoint atom has contribution exactly w^(p+1)/(p+1), because its interval abuts that endpoint. Endpoints with zero mass may be dropped.

Minimizing this sum subject to masses totaling one gives interior lengths 2/(2m+e) and endpoint lengths 1/(2m+e); this follows by weighted Hölder or strict convexity. The minimum is 1/[(p+1)(2m+e)^p], proving the bound. For p=∞ take the limit in p, or note that an interior atom covers at most 2δ length within distance δ and an endpoint covers at most δ.

## A uniform shift grid attains the bound for every row

Take a symmetric uniform N-point grid on the circle. For any x, partition the uniform circle into its nearest-grid cells around the translated grid points x+S. Couple each cell to its center. The cell size is 2/N and the distance magnitude is uniform on [0,1/N]. Folding maps the uniform circle to uniform on [0,1] and is 1-Lipschitz for circle geodesic distance, so the coupled distance satisfies the asserted bound in every row. The lower bound already pins the supremum.

For finite p the equality conditions at x=0 force 2m+e=N, each interior atom at the midpoint of its interval with mass 2/N, and each endpoint atom with mass 1/N. Unfolding yields equal weights on a regular symmetric circle grid (shifted by half a step or unshifted as the endpoint placement dictates). Thus within the class of stage schedules, equality is exactly the same sharp grid condition as the [all-radix spectral cutoff theorem](folded_tilt_optimal_schedule_rigidity_all_radices.md). With b equally likely choices per step at depth r, take N=b^r; both the transport accuracy and its exact-optimal schedules follow. This concerns the limiting atomic kernels; it is not a random finite-graph implementation estimate.
