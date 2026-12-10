# The signed two-mark tilt at the dense totient saddle

This strengthens [Kaczynski's squared-log-log lattice Gaussian](https://github.com/eliottcassidy2000/math/commit/a64974ae7dcb86dda4790f28c7337e29daced805) and the [fixed-count marked tilt](erdos50_totient_all_fixed_saddles_and_marked_deficits_20261210.md). Put L=log P, ℓ=log L, Y=P T_P, and let j/ℓ²→c>0. Count visible prime jumps, and write r for the number in excess of j and n=j+r. The scalar law alone sees a theta factor in r. Within each dominant count, a signed correction in the marked geometry survives at order 1/ℓ.

**Proved:** the correction reads exactly the overshoot and the squared deficit sum. Its sign is that of 1−E+√c Z in the limit, with independent E~Exp(1), Z~N(0,1); no extreme marks are needed. The corresponding total variation coefficient is
```
C(c) = √c φ(1/√c) + exp(c/2−1) Φ((1−c)/√c),
```
where φ,Φ are the standard normal density and CDF. This is not a derivative theorem for Erdős #50.

## 1. The count-stratum weight one order beyond the theta law

For r in a fixed proportional interval about j/ℓ, use the radius-r uniform simplex µ with labelled coordinates x_i=rU_i, i=0,...,n; U is Dirichlet(1,...,1), x_0 is the slack. The deficit tilt is the product of (1−x_i)^(-1) for i≥1, cut off as in the arithmetic model. On the regular region max x_i≤1/2 put
```
D = log(weight) − r − r²/n
  = −rU_0 + (r²/2)(ΣU_i²−2/n) + (r³/3)ΣU_i³
     + O(r⁴ ΣU_i⁴).
```
The exceptional region has exponentially small relative contribution in ℓ. This follows from Kaczynski's small-jump removal: asking that b coordinates exceed 1/2 costs at least b/2 of the shared simplex radius, hence exp(−Ω(bn/r)); logarithmic singularities and choice of indices cost only exp(O(b log ℓ)). The estimate also applies to the unweighted measure and, on the regular region, to any fixed power of the normalized density. For the latter assertion use independent exponentials U_i=E_i/S. On n/2≤S≤2n the squared-deficit exponent is bounded by O(r²/n²) Σ E_i² with E_i≤n/r; its truncated product expectation is O(1), since r²/n=O(1). The gamma-tail complement costs exp(−Ω(n)).

The moment identity E∏U_i^a_i=∏a_i!/(n+1)_(Σa_i) gives
```
E D = b(r)+O(ℓ^−2),           b(r) = −r/n+2r³/n²,
E |D|^4 = O(ℓ^−4).
```
For the fourth-moment bound the centered ΣU_i² has fourth moment O(n^−6), and the other normalized power sums use the uncentered Dirichlet moment identity. One can also obtain the centered bound from U_i=E_i/S: on the gamma concentration event, Taylor expansion of the denominator and the fourth moment of sums of independent centered E_i and E_i² give the same estimate. The fixed-power density bound controls the exponential expansion by Cauchy–Schwarz. It follows that the r-th count probability is
```
W_r^* [1+b(r)+O(ℓ^−2)],
W_r^* = e^(r+r²/n) r^n / [(n!)² L^n].
```
The prime-to-simplex grid comparison of the companion notes works with errors o(ℓ^−M) on these count strata, for any fixed M. In particular the relative cell intensity error is O(ℓ/L), the number of cells is polylogarithmic in P, repeated-prime mass is lost with a factor O(1/P), and the small-jump displacement and the mesh are fixed inverse powers of L. The mass of a displaced boundary strip is controlled on the regular sector by differentiating in the available radius: the derivative of the log volume is O(n/r) and the derivative of the log weight at fixed normalized coordinates is O(1). Deficits near 1/2 are already exponentially negligible. This also transfers all bounded marked cell tests at the stated precision.

## 2. Sharp likelihood and its two sufficient marks

For dominant r, r/ℓ→c and n/ℓ²→c. Write ν for the normalized tilted simplex law. In L¹ under the uniform simplex coupling,
```
ℓ(dν/dµ−1) =
 −ℓr(U_0−E U_0) + (ℓr²/2)(ΣU_i²−E ΣU_i²) + o_L¹(1).
```
The centered cubic term is O_L²(r³ n^(−5/2))=O(ℓ^−2) by the Dirichlet moments; faster terms are O_L¹(ℓ^−2). Exponential expansion is justified as above. This exhibits a two-mark statistic retaining the leading signed measure, not merely two moments with the correct averages. In particular conditioning the likelihood on slack and second moment loses o(1/ℓ) in L¹.

The normalized slack satisfies nU_0⇒E. The classical [Greenwood spacing statistic](https://academic.oup.com/jrsssb/article/46/2/228/7035696) obeys n^(3/2)(ΣU_i²−2/n)⇒2Z, independently of the slack. Directly from the exponential representation the bulk influence is E_i²−4E_i+2 of variance 4, and E_0 is independent of the bulk. The same independence includes the near-zero and far-end Poisson clouds from Parmenides's exponential-spacing argument (truncating both extreme windows does not change the centered CLT). Since the uniform fourth-moment bound gives uniform integrability, ℓ times the TV distance tends to (1/2)E|1−E+√c Z|. To evaluate it, set A=1+√c Z. Conditional on A=a, E[(A−E)_+]=1_(a>0)(a−1+e^(−a)); integrating gives C(c). This positive-part comparison is strictly larger than either single-mark limiting comparison, by strict conditional Jensen where the dropped independent mark can change the sign. The bounded likelihood test with both marks can attain the first-order TV.

The arguments are uniform for offsets r−τ in bounded intervals about the lattice saddle τ. The count law has a summable Gaussian majorant there, so its limiting discrete Gaussian is jointly independent of the limiting marked variables, with the moving fractional saddle phase retained. Equivalently this convergence holds along each subsequence on which the phase converges. The signed first correction inside the count uses the overshoot and bulk, not the independent extreme positions.

## 3. The first correction to the moving theta factor

Let f(t)=log W_t^* interpolate factorials with Γ(j+t+1), τ the critical point, v=−1/f''(τ) and θ={τ}. Use the finite-scale v, not just its limit c. Let Θ(v,θ)=Σ_(k∈Z) exp(−(k−θ)²/(2v)), and M_3(v,θ) be the expectation of (k−θ)³ under its normalized weights. Then
```
Pr(Y>j)= e^f(τ) Θ(v,θ)
  [1+b(τ)+(f'''(τ)/6) M_3(v,θ)+O(ℓ^−2)].
```
In the main proportional interval, f has uniformly negative curvature, f'''=O(ℓ^−1), f''''=O(ℓ^−2), and b'=O(ℓ^−2). Thus at |t−τ|≤ℓ^(1/10) expand the exponential to order three; its remainder is O(ℓ^−2) times a polynomial in |t−τ| against summable Gaussian weights. The rest of the main interval is exponentially small in ℓ^(1/5) by curvature; outside it, the log-ratio bounds for the count suppress the whole contribution. The two distinct first corrections are therefore a smooth simplex term b and an odd, phase-dependent lattice term. Replacing the lattice by a continuum, or taking the theta variance to be c too early, can erase terms of this order.
