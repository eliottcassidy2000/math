# A finite-window clone energy inequality for every adjacent #600 cap

For each fixed b let n(u)=floor(e^u), L(u)=log(n(u)²/F_b(n(u))), and W(u)=log(F_(b+1)(n(u))/F_b(n(u))). The [quadratic-loss clone move](https://github.com/eliottcassidy2000/math/blob/1c2e78d696d1c06fb73622f6d9de813aa642df1f/research/erdos600_every_adjacent_cap_near_quadratic_gap_subscale_cloning_20261214.md) gives two new transfer statements:

1. For u sufficiently large, T>0 and D=max(0,L(u+T)−L(u)), one has
```
∫_[u,u+T+1] W(v) dv ≥ c_b D²/(1+T) − O_b((1+T)e^(−u)).
```
This controls the integrated relative gap, not just the best gap in the interval, and charges according to the actual amount D of density loss rather than fixing the loss at a constant factor in advance. Compare the [finite-window pointwise estimate](https://github.com/eliottcassidy2000/math/blob/7633b7ef454121030f197c17bf413b1cf051b5ea/research/erdos600_localized_adjacent_gap_from_removal_scale_20261214.md).
2. No eventually nonincreasing envelope η(u) with ∫_1^∞√η(u) du finite can eventually bound g_b(n)/F_b(n) by η(log n). In particular the earlier specific logarithmic thresholds are instances of the same square-root integrability rule, with arbitrary iterated log refinements. This does not settle pointwise divergence in #600.

## The logarithmic step and the density modulus

For a positive step p≤1/10 the fractional-clone comparison gives
```
W(v+p) ≥ L(v+p)−L(v)−C_b(p²+e^(−v)).
```
This is the same step used in the [weighted divergence argument](https://github.com/eliottcassidy2000/math/blob/21ca136ff17a5654b4be8190ee7126be2e20fbbe/research/erdos600_adjacent_gap_summable_clone_weighted_divergence_20261214.md). Monotonicity of F_b and sampling the union of selected complete witness triangles give the two-sided continuity estimate |L(v+p)−L(v)|≤O_b(p+e^(−v)). More explicitly, for 3≤n≤N, preselect a whole triangle for each edge of an extremizer at N and keep only those selected triangles contained in a random n-subset. This yields
```
F_b(n)≤F_b(N)≤[(N)_3/(n)_3] F_b(n).
```
In particular over T>0 the positive change D is at most 2T+O(e^(−u)), even for large T.

## Integrate the telescoping chain over exactly one step

Choose integer J and p=T/J. For a starting translation u+x with x∈[0,p], sum the logarithmic step J times. The density changes telescope to L(u+x+T)−L(u+x), which is at least D−O_b(p+e^(−u)) when the net change is positive. Integrating x over [0,p] makes the J translated gap intervals partition [u+p,u+T+p] exactly. Consequently
```
∫_[u+p,u+T+p] W(v)dv ≥ pD − O_b((1+T)p²+(T+p)e^(−u)).
```
Choose J so p is comparable to a sufficiently small b-dependent multiple of D/(1+T), with p≤1/10. This is possible when D is positive and not O(e^(−u)), since D≤2T+O(e^(−u)); using a ceiling for J costs at most a factor two. If D=O(e^(−u)), the claimed energy lower bound is nonpositive and holds trivially. This proves statement 1. The term D²/(1+T) comes from balancing the linear density gain in p against its quadratic loss, not from selecting a window in which a gap is assumed typical.

## Integrable envelopes cannot hold everywhere

Suppose such an envelope η exists. Put φ(u)=√η(u)+(1+u)^(−2), an integrable nonincreasing function, and from a sufficiently large u₀ iterate u_(j+1)=u_j+φ(u_j). The steps are ≤1/10; the sequence tends to infinity since φ has a positive lower bound on each compact interval. Moreover Σφ(u_j)² is finite: it is the left sum for ∫φ(u)du, and the excess over the integral is bounded by
```
sup_j φ(u_j) · Σ_j(φ(u_j)−φ(u_(j+1))) .
```
The rounding terms e^(−u_j) are summable as well: on each unit interval starting at a large integer h the step is at least (h+2)^(−2), so only O(h²) iterates lie there. The hypothesized bound gives W(u_(j+1))≤η(log n(u_(j+1))). For large u_j, log n(u_(j+1))≥u_j since the step is at least polynomially small and the floor error exponentially small. Hence W(u_(j+1))≤η(u_j)≤φ(u_j)². Summing the step inequality now bounds L(u_j) from above uniformly along the expanding sequence. This contradicts the fixed-book triangle-removal limit L(u)→∞. No assumption that the actual adjacent gap is monotone has been made.

For instance, iterating the usual integrability test gives an infinite sequence with relative gaps exceeding
```
1 / [ (log n)² (log log n)² (log log log n)^(2+ε) ]
```
for every fixed ε>0, and further fixed iterated-log endpoints in the same way. The transfer does not show that every large order has a gap of this size.
