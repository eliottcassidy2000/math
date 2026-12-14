# Strongly polynomial Hall decoding on forests by propagating price curves

The [forest two-state decoder](https://github.com/eliottcassidy2000/math/blob/f5fcaf3506286b0147572a2ac37b4b90c175a98e/research/erdos600_hall_width_one_forest_exact_two_state_20261214.md) uses a scalar per articulation at each trial price and recovers the exact answer by rational bisection. The same recursion can carry **all prices at once**: each parallel bundle contributes at most one breakpoint per row to any descendant-composed message. This gives a strongly polynomial arithmetic algorithm, with O((n+R)² log(n+R)) rational operations as a simple implementation, where R is the number of two-parent rows. The count is independent of coefficient bit lengths and no magnitude alphabet is needed. It allows signed rational coefficients, parallel gains that disagree, nonnegative unary exit tolls, and arbitrary positive rational source masses.

## One bundle is a fixed concave envelope

For a nonroot vertex v and its parent, put
```
H_v(a)=min_s [a|s|+Σ_e |A_e+B_e s|],       b_v=Σ_e |B_e|.
```
Here e runs over the bundle and the parent is pinned to 1. For a<−b_v the expression is unbounded below. For a≥−b_v it is finite and the minimum is attained at 0 or at some s=−A_e/B_e; the flat-tail equality case also attains at one of these points. Hence on its finite domain H_v is the lower envelope of R_v+1 affine lines with nonnegative slopes. It is concave, nondecreasing, with at most R_v breakpoints. All its lines and breakpoints are independent of the trial price λ. Compute their intercepts by sorting the row kinks and sweeping the hinge sum; then compute the lower envelope by slope order.

In the subtree, before attaching the parent edge, put
```
a_v(λ)=ℓ_v−λ m_v+Σ_children γ_child(λ).
```
As long as every child message is finite and a_v(λ)≥−b_v, the included-edge message at fixed parent value t is γ_v(λ)|t|, with γ_v=H_v∘a_v. If the new inequality fails, taking vertex v nonzero with parent zero produces a negative trial direction. If a child already failed, its zero-parent witness extends by zero throughout the rest. These are the false/true branches of the exact decision λ>h.

## Concavity prevents breakpoint multiplication

Inductively each γ_v is continuous, concave and nonincreasing on a closed price interval starting at zero. The function a_v is therefore strictly decreasing, with slope at most −m_v, and piecewise affine. Merge child breakpoint lists, add the affine source toll, and truncate at the earliest inherited cutoff or the solution of a_v=−b_v. Next insert the preimage of every breakpoint of H_v that lies in the image of the remaining interval. There is at most one preimage each because a_v strictly decreases; merge these in one sweep. This gives γ_v. Concavity is preserved under composition of the concave a_v with the concave nondecreasing H_v. By induction the number of finite interior breakpoints in the message is at most the total number of two-parent rows in its subtree, including its parent bundle.

At a component root the trial is nonnegative exactly while descendants are finite and a_root≥0; solve for the first boundary of those conditions. The minimum over components is h. All cutoffs are exact rational intersections of affine lines. A witness at equality is available: if the root price condition is tight set the root magnitude to 1; if a zero-parent cutoff is tight set its triggering vertex magnitude to 1 with its parent zero. Propagate the stored minimizing row kinks downward. At an inherited cutoff propagate the triggering vertex instead. This always gives a nonzero vector at ratio h, including endpoint ties.

There are O(n+R) entries to process at any node. Even straightforward sorting and summing child breakpoint changes costs O((n+R) log(n+R)) operations per node. Rational bits remain polynomial: on any piece the message is the cost of an actual subtree input normalized at its boundary, every nonzero amplitude a product of ratios of input coefficients along a tree path. The affine coefficients are sums of costs and masses of this vector; knots are intersections of such rational affine pieces or roots of the cutoffs. Computing and reducing these quantities creates no exponential bit length. This gives the claimed strongly polynomial bound without invoking an oracle for general linear programming.

## The linear number of pieces really can occur

Take a root of unary toll 10 and unit mass, with three leaves of tolls 1+i/4 for i=1,2,3 and unit masses. Each bundle is a single row with coefficients 1,1. Then γ_i=min(1,1+i/4−λ) until its zero-parent cutoff at 2+i/4. The anchored root profile is 10−λ+Σγ_i and has all three distinct kinks at 1/4,1/2,3/4 before the optimum 9/4. With arbitrarily many leaves use tolls 1+i/(R+1) and a large root toll, obtaining R distinct knots. This is an output-size example for full price profiles, not a quadratic-time lower bound for the optimum alone.

The [scalar articulation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/502fc2febd1992ee0451a7c03499dc52e042de15/abstract-concepts/hall-articulation-scalar-positive-folding-bipartite-blocks.md) provides the one-coordinate gluing rule. The [two-port hinge realization](https://github.com/eliottcassidy2000/math/blob/823ee6802bc8f85b587a08538e91708157100264/research/erdos600_hall_two_port_hinge_realization_20261214.md) concerns varying a boundary ratio rather than a trial price; a two-port seam does not inherit this one-parameter no-multiplication claim. [The radial cut recursion](https://github.com/eliottcassidy2000/math/blob/90254aa35fb86ec17d9e276913b14bce38489ee2/research/square_sum_radial_exact_multiband_mobius_20261214.md) is another archive example where retaining the right scalar parameter turns repeated local changes into an exact global recurrence.
