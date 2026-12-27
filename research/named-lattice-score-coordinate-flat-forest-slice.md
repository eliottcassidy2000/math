# A single named lattice score is asymptotically flat, even in the giant strong block

**Proved for every fixed positive integer dilation q.** For a uniform lattice point of the named score permutohedron P_n(q), a fixed coordinate is asymptotically uniform in total variation on {0,…,q(n−1)}. For a uniform **relative-interior** point the same is true on {1,…,q(n−1)−1}. At q=1, after removing the tight ordinal tails, a uniformly marked vertex in the giant strongly connected score block has this same uniform law on its own internal scale, jointly with the limiting tails. This is not the concentrated binomial score law of a uniform random tournament and does not identify the giant's Hamilton-count distribution.

## Exact one-coordinate forest slice

Let m=n−1 and fix the first score s, writing k=qm−s. Then the remaining score slice is
```
P_m(q) + B_k,    B_k={y∈[0,q]^m : Σ_j y_j=k}.
```
Each arc from the marked vertex contributes y_j to its other endpoint, giving this equality before taking integer points. Let N_+(s) count closed lattice points in the slice, and N_−(s) count **interior points of the original polytope** in the slice. For 0<k<qm the slice meets the relative interior (take the symmetric point of P_m and the constant point of B_k); original interior then agrees with slice interior. At the two endpoints N_−=0.

For a forest F on the other m labels and each component C put a_C=q|C|. The exact formulas are
```
N_+(s) = [z^k] Σ_F q^|E(F)| ∏_C (1+z+⋯+z^(a_C)),
N_−(s) = [z^k] Σ_F q^|E(F)| ∏_C (z+⋯+z^(a_C−1)).
```
The interior factor is zero when a_C=1. Closed and open one-dimensional fiber counts each increase by q on adding a root segment of lattice length q, provided that the fiber intersects the relevant body. For the open recurrence, project relative-interior lattice points; because B_k is full-dimensional in its fixed-sum affine space when 0<k<qm, the fibers above the interior of each contracted projection are nonempty open intervals, and adding the segment increases their integer count by exactly q. The closed recurrence includes the zero-length case. Iterating deletion–contraction over the root segments of P_m(q) expands the sum over all forests with weight q^|E(F)|. The remaining body is the projection of B_k onto component-coordinate sums. That projection has capacities 0≤y_C≤q|C| and total k; its relative interior uses strict capacities. For one component the lone coordinate is k; the strict test is still valid since 0<k<qm. This proves both formulas.

At q=1,n=6 the closed and interior score histograms are
```
(291,525,650,650,525,291)
(0,125,155,155,125,0).
```
At q=2,n=4 they are (19,27,36,37,36,27,19) and (0,12,18,19,18,12,0). Enumeration of fractional-share-free integer assignments, deduplicated by named score, and independent forest convolution agreed on all tested slices (38,718 assignments at q=1,n=2…6; q=2,n=3,4; and q=3,n=4).

## Flat limit with the original labeled conditioning intact

First sample F with weight q^|E(F)|∏_C(a_C±1) (plus for closed, minus for interior). Independently given F, sum uniforms on the component intervals [0,a_C] or [1,a_C−1]. The two coefficient formulas show this is an exact sampler for k alone. In particular, writing E_± for expectation under those forest weights,
```
Var(s) = (q²/12) E_± Σ_C |C|² ± qm/6.
```
Each conditional mean is qm/2, and the variance formula is that of a sum of independent discrete uniforms.

With ρ=1/(eq), the tilted component coefficients are
```
a_j^(±) = ρ^j q^(j−1) j^(j−2)(qj±1)/j!  ~  (2π)^(-1/2) j^(-3/2).
```
Their sums are A_±=1±1/(2q), by the rooted and unrooted tree series at 1/e. The weighted forests form the assembly of these components. The one-large-component coefficient argument used for the [uniform named score block law](https://github.com/eliottcassidy2000/each-problem/commit/c25e30333790d96413555ef0d648ea622fe36f3b) applies here with exponent 3/2: for each fixed r, a^{*r}_m/a_m→rA^{r−1} by splitting the convolution into bounded ends and its middle. The middle is dominated by a constant times the summable tail of a. Also a*a≤C a, after excluding finitely many small indices or checking them directly (the minus q=1 sequence starts at j=2, and its convolution support starts at j=4). This dominates the exponential coefficient sum. Thus the probability of one giant of order m−j tends to e^(−A)[z^j]exp(Σ a_i z^i), for each fixed j. These masses sum to one, yielding giant size m−O_P(1) in this auxiliary forest.

Given the forest and the other component draws, the coordinate is uniform on one subinterval of the full target range, of length q times the giant size plus or minus one. Its conditional total variation distance from the full uniform distribution is exactly the fraction of sites outside that subinterval, at most q(m−giant)/(qm±1). Tightness gives o(1) in expectation. In particular the normalized centered coordinate tends to Uniform[−1/2,1/2] and Var(s)~q²m²/12. This auxiliary giant forest is a sampler for a **single coordinate** and is not the giant ordinal score block itself.

At q=1, conditional on the ordered block membership and the smaller blocks, the giant score vector after subtracting its fixed exterior wins is exactly uniform on the **named interior scores** of its order. This follows directly from the ordered-block bijection in the linked score-block theorem (uniform on scores, not on orientations). Apply the interior coordinate law conditional on that order and on any uniformly marked giant vertex. Since the giant order tends to infinity and the tails are tight, the centered internal coordinate converges jointly with the tails to a uniform variable independent of their limit. No conclusion on multiple marked coordinates or on Hamilton counts follows from this one-coordinate marginal.

Three archive lenses: the [path-locked forest count](https://github.com/eliottcassidy2000/math/blob/5d13c56b9692bf31da7833ad5c4ccf953ae06fcf/05-knowledge/results/session56_rmq_lca_connections_20261025/score-forest-counts/REPORT.md) supplies deletion–contraction without a mark; [literal chord slices](https://github.com/eliottcassidy2000/math/blob/5d13c56b9692bf31da7833ad5c4ccf953ae06fcf/research/literal-radius-chord-two-slice-square-sum-stitch-floor.md) retain a physical equality before summing over lattice points; [early finite score corrections](https://github.com/eliottcassidy2000/math/commit/dbaa4af3c8b823cda9ec7ab194d9b4a28e6374f8) already separate the score-square Hamilton term from later cycle data, which the coordinate law cannot supply.
