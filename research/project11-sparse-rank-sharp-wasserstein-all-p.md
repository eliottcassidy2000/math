# Sharp W_p stability of sparse shifted-rank curves

The [sharp W₁ result](https://github.com/eliottcassidy2000/math/blob/bb87066486b5d2c610bde845569563bc105c4f8a/research/project11-sparse-rank-sharp-wasserstein-stability.md) prices area under the difference of the CDFs. For higher Wasserstein powers, one also needs to know how far a transport path can continue before that difference changes sign. This gives a sharp transition at p=2.

Let μ,ν be probability laws with at most K≥2 atoms each, on a common interval of length R>0, with equal means. Put ε=‖F_μ−F_ν‖∞, F_μ(h)=E_μ min(h,X). Then for every finite p≥1,
```
W_p(μ,ν)^p ≤ C(K,p) R^(p−1) ε

C(K,p) = [2+(2K−3)·2^(1/(2−p))]^(2−p)   for 1≤p<2,
         2                                 for p≥2.
```
Both constants are sharp; at p≥2 a two-atom example already approaches equality. For K=1 equal means imply equal laws. At p=1 this gives 4K−4. In particular **W₂²≤2Rε, independently of the number of atoms**, and the same upper bound by 2Rε holds for arbitrary probability laws of equal mean on a common compact interval, by the direct argument below or approximation.

## The marked transport intervals

Use the increasing quantile coupling. It is optimal in one dimension for this cost: for x≤x' and y≤y', the uncrossing inequality
```
|x−y|^p+|x'−y'|^p ≤ |x−y'|^p+|x'−y|^p
```
follows from convexity, and successive uncrossing of discrete transfers gives the quantile coupling. At each cut z, only one direction of transport crosses; its mass is the absolute CDF difference at z. In particular a transfer x→y can traverse only one connected interval on which that difference has its corresponding nonzero sign. It cannot cross a stretch of zero flow or a neighboring interval of opposite sign.

For a nonzero run I write ℓ for its length. Its W₁ contribution is the area of the absolute CDF difference there, hence the absolute change in F_μ−F_ν along I. That change is at most ε on the first and last runs, and 2ε on any middle run. Since every individual trip in I has length ≤ℓ, its W_p^p contribution is at most ℓ^(p−1) times its W₁ contribution. There are at most 2K−1 nonzero sign runs (merging consecutive constant-sign intervals between joint atoms), with disjoint lengths summing to at most R. Equal means make the difference curve start and finish at zero; any nontrivial example has both directions of transport.

For 1<p<2, set α=p−1. Hölder gives Σ c_i ℓ_i^α≤R^α(Σ c_i^(1/(1−α)))^(1−α), with boundary coefficients c_i=1 and internal coefficients 2. This is maximized by using the largest allowed number of runs. At p=1 just sum c_i. For p≥2 use c_i≤2 and Σℓ_i^(p−1)≤R^(p−1). The latter proof does not need an atom bound. For general compactly supported laws it follows by approximating each law by conditional means on small common bins; that preserves its mean and converges in every finite W_p.

## Sharpness and what cannot be recovered

For 1≤p<2 choose 2K points with successive distances proportional to c_i^(1/(2−p)), where c_i=1,2,…,2,1. Prescribe the signed CDF difference to have alternating signs and heights ε c_i/ℓ_i on their 2K−1 intervals. The jumps give K masses of each sign at alternating points, and choose ε to make each set of masses sum to one. Integrating shows equal means and gives the difference-curve endpoint values 0,±ε,…,0. By symmetry the common mean is the interval midpoint. Quantile transport moves only between adjacent points, so each contribution equals ε c_i ℓ_i^(p−1); there is equality in the stated bound.

For p≥2 use four points, with successive gaps a,R−2a,a. The same sign-run construction gives exactly
```
W_p^p / ε = 2 a^(p−1) + 2 (R−2a)^(p−1),
```
tending to 2R^(p−1) as a tends to zero. Thus no atom-separation hypothesis or K factor is needed for squared Wasserstein stability. The sharp constant is compatible with a prescribed midpoint; for narrower supports translated around a prescribed interior mean the scaled versions apply, without claiming this constant is sharp for every fixed off-center mean and a fixed full interval.

Two limitations are important. Without a common finite support bound, even two atoms do not control W_p for p>1 at a prescribed mean m>0. Take ν=δ_m, choose 0<ε<m, and for T>m put mass ε/(T−m) at T and the rest at c=m−ε/(1−ε/(T−m)), which is positive for large T. The means agree, the transform error is ε, and W_p^p≥ε(T−m)^(p−1). Conversely on a fixed interval, no uniform W_∞ modulus follows: for m=R/2 the same two-atom construction with T=R and ε tending to zero gives maximal transport displacement at least R/2.

For a noisy mesh with maximum gap Δ and candidate error η at every sampled point, the transform-difference bound ε≤2η+Δ/2 carries these inequalities over directly. So the quadratic Wasserstein ball can be certified independently of K on bounded support. It still does not identify atom names or arbitrary small splits.

Archive parallels: the [pointwise Wasserstein law for folded schedules](https://github.com/eliottcassidy2000/math/commit/e89af2480ac9d6bf487d3116c8d141c351883cae) distinguishes area from transport length; [quantile squares in restart classification](https://github.com/eliottcassidy2000/math/commit/33b72d4e8561d33c05ef1ccf618064690f0a35d8) motivate keeping a coupling rather than marginal moments; [shared multipole secants](https://github.com/eliottcassidy2000/math/commit/1e15e2f7323644646a07aa41947ed8c098853c6d) separate a local slope discrepancy from a global reconstruction. The sign-run decomposition is on the distance laws, not on named Witt cells.

**The p≥2 constant is sharp even at any prescribed mean m strictly inside a fixed interval.** Translate the interval to [0,R]. In the same four-point construction give the first and last excursions lengths a,b with a+b=δ and central length R−δ. After normalizing the masses, the common mean is
```
(R−b)(1/b+2/(R−δ)) / (1/a+1/b+2/(R−δ)).
```
For fixed δ, it moves continuously from 0 to R as a moves from 0 to δ. Pick a,b realizing m exactly. As δ tends to zero, the two endpoint transport costs divided by ε vanish and the middle cost tends to 2R^(p−1). No extra atom is needed. This argument is specific to the p≥2 supremum; the finite-p exact maximizing lengths for p<2 in the previous construction use a centered mean.
