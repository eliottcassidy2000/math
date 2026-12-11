# Sparse CRT: the critical-depth crossover and a finite Poisson TV bound

2026-12-11. For the sparse bipartite square-bottleneck model of [Euler's Poisson bracket](kaczynski_sparse_crt_supercritical_sandwich_and_certificate_rate_20261211.md), the finite certificate depth and the distance to the leaf threshold have one crossover. Let c=c_ℓ and ℓ log(c/e)→s∈R. Put F(s)=sqrt(6s/(1−exp(−s))), extended by F(0)=sqrt(6). Then the unresolved root probability is asymptotic to 2F(s)/(e sqrt(ℓ)), including either side of the threshold. In the graph with |log(c/e)|=O(1/log n), this gives a total variation bound O((log n)^(−1/2)) to Poisson(1/4) for the actual saving ν−b, not only a certificate failure probability. It does not determine the supercritical law at fixed c>e.

## 1. Critical-window scaling on the Poisson tree

Let f₀=0,g₀=1, f_(j+1)=exp(−c g_j), g_(j+1)=exp(−c f_j). Write ρ=W(c)>0 for the solution of ρ exp(ρ)=c and x*=ρ/c for the scalar fixed point. In the coordinate t=c(x−x*), one scalar step is H(t)=ρ(exp(−t)−1). For δ=log(c/e) near 0, ρ=1+δ/2+O(δ²), and the two-step map is
    H(H(t)) = t [1+δ−t²/6+O(δ²+|δt|+|t|³)].
The vanishing of the quadratic term at δ=0 is essential. The lower and upper even iterates are on opposite sides of zero, and their absolute sizes are nonincreasing. They stay strictly on their respective sides by strict monotonicity of H composed with itself.

Set q_j=1/t_j² for either sequence, with j counting pairs of steps. After a fixed entrance depth at which |t| is small, Taylor expansion gives
    q_(j+1) = (1−2δ) q_j + 1/3 + O(δ² q_j + |δ| sqrt(q_j) + 1/sqrt(q_j)).
The entrance q_j is bounded independently of ℓ at any fixed entrance depth, by continuity at c=e. When |δ|≤C/ℓ the displayed upper bound implies q_j=O(ℓ) for j≤ℓ/2 (iterate the bound (1+C'/ℓ)q_j+C'). Also the average of 1/sqrt(q_j) tends to zero: after any chosen fixed number of steps the critical sequences are arbitrarily close to zero, this persists by continuity for nearby c at that step, and monotonicity preserves the bound thereafter. Consequently the sum of all recurrence errors is o(ℓ). Iterating the affine main part and dividing by ℓ gives
    q_floor(ℓ/2)/ℓ → (1/3) integral_0^(1/2) exp(−2s y) dy = (1−exp(−s))/(6s).
The limiting constant at s=0 is 1/6. One extra scalar step reverses the sign and changes the magnitude by 1+o(1), so the result holds at odd depth as well.

In particular sqrt(ℓ)(c f_ℓ−ρ)→−F(s) and sqrt(ℓ)(c g_ℓ−ρ)→F(s). The two square-bracket intensities, μ_ℓ^−=(c f_ℓ)^4/4 and μ_ℓ^+=(c g_ℓ)^4/4, satisfy
    sqrt(ℓ)(μ_ℓ^±−ρ⁴/4) → ± F(s).
The finite-depth gap tends to the critical coefficient as s→0, drops exponentially after taking the s→−∞ limit of this crossover function, and grows like 2 sqrt(6s) in scaled units as s→+∞. The statements about s→±∞ describe the function, not uniformity outside the compact critical window. By the same argument or subsequential compactness, the convergence is uniform as a function of s in compact sets.

## 2. Polynomial-precision Poisson calibration at increasing depths

Consider G(n,n,c/n) with |log(c/e)|≤C/log n. Fix 0<θ<1/2 and set ℓ=floor(θ log n). For a square, explore the four outward neighborhoods excluding its square edges; mark it all-F or no-B using the certificates when the exploration is a tree forest, and otherwise do not count it in either variable. Let X,Y be the two resulting counts. As in the [local safe-matching argument](kaczynski_sparse_crt_supercritical_sandwich_and_certificate_rate_20261211.md), on the event that every square neighborhood is a disjoint forest and there are no larger non-star bicliques, X≤ν−b≤Y. This step uses valid exterior-safe matches, not any assumed independence of the unresolved squares.

For clarity, a growing-depth Poisson approximation for X and Y is needed in addition to that bracket. Here is a factorial-moment proof. For r≤K=floor(log log n), expand the factorial moment by ordered tuples of distinct squares. An overlapping tuple has some component with two distinct cycles, so its union shape has E−V≥1. There are at most (2r)^(4r) equality patterns for the two sides' vertex slots. Each pattern contributes at most n^(V−E) C₀^(4r) for a fixed C₀. Thus all overlapping tuples together contribute n^(−1+o(1)), uniformly in r.

For disjoint specified squares condition on their edges. Choose θ<β<1/2. The 4r independent Poisson(c) comparison trees through depth ℓ have expected total size O(r n^θ), using c^ℓ=O(n^θ). The chance of exceeding n^β is O(r n^(θ−β)). Up to that cap, the sequential exploration couples to the independent trees with error O(n^(2β−1)+r n^(β−1)): each offspring draw differs from independent Poisson by O((n^β+r)/n) in total variation (binomial-to-Poisson plus changing its mean), and all revisits or extra edges among exposed vertices cost the same summed bound. Edges in the conditioned squares are excluded from the outward exploration. The bracket's global forest event fails with polynomially small probability by this same estimate for one and two specified squares, summing against their O(1) expected counts, and by the first-moment K_(2,3) and intersecting-square bounds.

A disjoint ordered r-tuple has total presence weight (n)_(2r)^2 (c/n)^(4r)/4^r. Its ideal mark probability is f_ℓ^(4r) for X and g_ℓ^(4r) for Y. Combining these estimates gives, for some η>0 depending on θ and C,
    E[(X)_r]=(μ_ℓ^−)^r+O(n^(−η)),    E[(Y)_r]=(μ_ℓ^+)^r+O(n^(−η))
uniformly for r≤K. Constant factors raised to r or r powers are n^o(1), so they are absorbed in η.

For a count Z with these moments, use the finite alternating inclusion-exclusion for P(Z=k) obtained by multiplying (1−1)^(Z−k) by binom(Z,k). Truncate after j=floor(K/2)−1 for k<floor(K/2). The error is bounded by the next factorial moment divided by k!(j+1)!, via the alternating binomial bound. Bound the tail k≥floor(K/2) by the factorial moment of that order divided by its factorial. Apply the same procedure to its Poisson comparison. Since the means are bounded and (log log n)! beats any fixed power of log n, the total variation calibration errors are o((log n)^(−A)) for every fixed A. This quantitative step does not assert independent marks on the original finite graph.

## 3. TV bound for the actual saving

Where the bracket is valid, the saving equals X unless Y exceeds X. The probability of this is bounded by E(Y−X), because X≤Y holds by definition even outside the global forest event. The first moments above give E(Y−X)=μ_ℓ^+−μ_ℓ^−+O(n^(−η)), and the Poisson calibration holds in TV. Thus
    d_TV(Law(ν−b),Pois(1/4))
    ≤ (μ_ℓ^+−μ_ℓ^−) + |μ_ℓ^−−1/4| + o((log n)^(−1/2)).
Here |μ_ℓ^−−1/4|=O((log n)^(−1/2)) by §1 and ρ−1=O(1/log n). In particular if (log n)log(c/e)→v, a concrete upper bound is limsup sqrt(log n) d_TV≤3F(θv)/sqrt(θ) at any fixed θ<1/2. This is an upper bound from certificates, not a matching lower bound or an expansion of the true limiting law.

## Dictionary and numerical check

The [critical certificate rate](gauss_sparse_crt_matching_critical_window_certificate_rates_20261211.md) identifies the O(1/sqrt(log n)) unresolved fraction. The new pieces here are the exact two-sided crossover function and the separate growing-depth factorial calibration. The [parent-edge logarithmic crossover](kaczynski_erdos50_thin_parent_boundary_log_crossover_20261211.md) also retains a moving cutoff rather than only a pointwise limiting exponent; here the sum of an affine reciprocal-square recurrence replaces the tail integral. The [rooted/unrooted tournament probes](riemann_tournament_signed_switching_cycle_syndrome_artin_20261211.md) give another case where local marked data and an unmarked count cannot be identified without calibration.

```js
function run(ell,s){
 const c=Math.E*Math.exp(s/ell);
 let f=0,g=1;
 for(let i=0;i<ell;i++)[f,g]=[Math.exp(-c*g),Math.exp(-c*f)];
 const q=s===0?6:6*s/(-Math.expm1(-s));
 const tree=Math.sqrt(ell)*Math.E*(g-f)/2;
 const square=Math.sqrt(ell)*(c**4/8)*(g**4-f**4);
 if(Math.abs(tree/Math.sqrt(q)-1)>.02||Math.abs(square/Math.sqrt(q)-1)>.02)throw Error([s,tree,square,q]);
 return [s,tree,square,Math.sqrt(q)];
}
console.log([-4,-1,0,1,4].map(s=>run(50000,s)));
```
