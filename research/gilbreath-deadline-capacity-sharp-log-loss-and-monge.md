# Deadline capacity: sharp logarithmic loss, equal spacing, and faster menus

Start from the [exact nested deadline capacity](gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md) and its [sparse-menu construction](gilbreath-deadline-capacity-sparse-menu.md). For positive endpoint masses a<b put δ=log(b/a). The edge weight depends **only** on δ:
```
g(δ) = (exp(δ)−1) exp(−δ exp(δ)/(exp(δ)−1)).
```
The first edge out of zero has weight exactly 1, independent of its positive endpoint.

## The sharp log-gap cost is δ²/24

An interval [a,b] partitioned into smaller positive edges has total weight at most integral_a^b exp(−f'(x)) dx = δ/e, where f(x)=x log x. Jensen on each subinterval proves it, with the fine-mesh limit attaining the supremum. Hence the exact worst ratio of fine to coarse exponentiated capacity *on one edge* is (δ/e)/g(δ). With t=δ/2 its logarithm is
```
L(δ) = t coth(t) − 1 − log(sinh(t)/t).
```
It is at most δ²/24 for every δ>0, with asymptotic equality as δ→0: its derivative with respect to t is 1/t−t/sinh²(t), at most t/3. For t≥sqrt(3) the last inequality is immediate. At smaller t, the power series of sinh²(t) has leading coefficient 1 on t²; each successive coefficient ratio is at most 1/3. Thus sinh²(t)≤t²/(1−t²/3), giving the derivative bound. Integration from 0 gives L≤t²/6. Expansion at 0 gives L=δ²/24+O(δ⁴).

For menus with identical first and last mass, if each coarse edge hiding a removed mass has log span at most δ, the entire capacity drops by at most L(δ), hence at most δ²/24 nats. Unchanged edges do not contribute a loss. The constant 1/24 is sharp for this general bound: take K equal-log-span coarse edges and refine each densely. The fine and coarse partition functions approach 1+Kδ/e and 1+K g(δ). Send K to infinity first and then δ to zero. This does not assert that any particular binning algorithm needs that worst-case loss.

## The edge is strictly concave and the finite optimization is Monge

For δ>0 put A=exp(δ)/(exp(δ)−1)². Direct differentiation gives (log g)'=δA>0 and
```
g''/g = A·[(t coth(t)−1)²−t²] < 0.
```
The sign follows from 0<t coth(t)−1<t, the upper inequality being 2t/(exp(2t)−1)<1. Thus for a continuous menu with k≥2 deadlines between specified positive outer masses, the optimum includes those endpoints and uses equal logarithmic spacing. This follows by Jensen for the k−1 positive gaps; strict concavity makes the spacing unique.

For a finite ordered set with logarithms x_a, if a<a'<b<b', the concavity inequality is
```
g(x_b−x_a)+g(x_b'−x_a') ≥ g(x_b'−x_a)+g(x_b−x_a').
```
It remains valid when a is the zero vertex, because its weight is constantly 1 and g is increasing. Adding the previous-layer value V(a) to each edge out of a preserves this inequality. The **largest** maximizing previous index is therefore nondecreasing with the end index b: if the optimizer moved left, the displayed inequality and its two optimality inequalities would imply a tie at the larger optimizer, contradicting the tie rule. Feasible previous indices form initial segments a<b, so the usual divide-and-conquer search for these ordered argmaxes costs O(m log m) comparisons per layer instead of O(m²). At each recursive split, only the maximizing index at the middle output is needed to bound the two remaining search ranges. This gives O(km log m) exact real-arithmetic comparisons for the unanchored finite menu.

These bounds identify how to preserve channel capacity in the synthetic suffix model. They say nothing about the distribution of true prime gaps or about retaining a prescribed input prior.
