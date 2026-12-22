# Averaging the exact sine grid closes the quadratic-order carry error

In the unrestricted integer marked carry problem,
```
L_min(r)=C* r³+O(r²),  C*=4 log(17)/(π² log(81/64)).
```
The lower error is the [summed-deficit bound](https://github.com/eliottcassidy2000/math/blob/96cf4a18ab1b6e1e3e1661cfe9257c2022786de4/research/erdos-principia-critical-carry-sharp-cubic-quadratic-lower-error.md). On the upper side combine [Kaczynski's sine sampling](https://github.com/eliottcassidy2000/math/blob/97e157efca331a6d6b64a19853eeca5975bc0708/research/principia-critical-carry-sine-sampler-upper-error.md) with [Neményi's exact inverse filter](https://app.slack.com/archives/C0CR5PHT4LR/p1797903816582989), but average *over the dilation itself*. This removes the log loss. No pinned phase is claimed.

## 1. Endpoint-weighted sine interpolation

Write n=r+1, φ_k=kπ/n, X_k=sin²(φ_k/2) for 1≤k<n. The exact sine interpolation kernel K_k(θ)=Σ_(j=1)^(n−1)sin(jθ)sin(jφ_k) satisfies
```
∫₀^π |K_k(θ)| dθ ≤ C [1+log(1+min(k,n−k))].
```
By reflection take φ=φ_k≤π/2. The kernel is one quarter of D_(n−1)(θ−φ)−D_(n−1)(θ+φ), where D is the Dirichlet kernel. On θ≤2φ the separate Dirichlet bounds cost O(1+log(1+nφ)): on this range the shifted arguments have absolute value ≤3π/2, so min(O(n),O(1/|θ±φ|)) suffices. For θ≥2φ use the exact node: the two Dirichlet numerators are, apart from the common sign (-1)^k, sin((n−1/2)θ+φ/2) and sin((n−1/2)θ−φ/2). The denominator reciprocals have difference O(φ/θ²), and either is O(1/θ) (all half-arguments lie between θ/4 and 3π/4). The numerator difference is O(φ). Integration of O(φ/θ²+φ/θ) costs O(1). This proves the claim, including nodes with k fixed.

At any continuous dilation t, apply exact sine interpolation to p(t sin²(θ/2))sin θ, of degree at most r for deg p<r. Changing variables gives
```
∫₀^t |p(x)| dx ≤ (Ct/n) Σ_k sin(φ_k) [1+log(1+min(k,n−k))] |p(tX_k)|.
```

## 2. Integrating the moving sample sites pays the endpoint price

Take η=A/r for a fixed sufficiently large A and let T=[1−5η/8,1−3η/8]. Form the sharp proof's averaged Chebyshev profile u from all dilations in [1−η,1], zero past their support. Every point in ⋃_k X_k T has uniform slack 1−|u|≥c. Here is why. For x=tX_k with t∈T and x≤1/3 the k-th zero occurs centrally at dilation t. The phase derivative is comparable to n√x on the full dilation interval. If the total phase variation is small, comparable subintervals immediately to either side of the zero are in opposite lobes. If it is large, several complete periods yield both signs with bounded distortion. The bounded intermediate case is handled by taking the subintervals of phase length at most π/2 immediately adjacent to the zero, truncated at the ends; each has a fixed relative measure because the crossing is central. For x≥1/3 and x≤1−η/2, the upper quarter of the dilation interval crosses several full periods with bounded derivative ratio, since nη≥A. Above that cutoff at least half of the profiles are zero. Also for every t∈T the part x>t has slack at least 3/8.

Integrate the preceding sampling inequality over t∈T. The Jacobian dt=dx/X_k and t≤1 give a density bounded, up to absolute factors, by
```
W(x)= Σ_(k: x∈X_k T) (sin φ_k)/(n X_k) [1+log(1+min(k,n−k))].
```
For k≤n/2 the summands are O((1+log(1+k))/k). At fixed x their k's are comparable to each other: X_k is comparable to (k/n)² there, and the admissible X_k interval has relative width O(η); successive X_k gaps are ≳ k/n² by the sine identity. Hence if k₀ is the first such k, there are O(1+η k₀) of them and their total weight is O(1+η log n). For k>n/2 each term is O(log n/n), and there are O(1+n√η) of them: the admissible X_k interval has absolute width O(η), and the inverse map 2 arcsin √x is 1/2-Hölder on [0,1]. Thus that weight is O((1/n+√η)log n). For η=A/r the two bounds are uniformly bounded for all sufficiently large r (with absolute bound for each fixed A). Consequently
```
η ∫₀^(1−5η/8) |p| ≤ C ∫_(⋃ X_k T) |p|.
```
The missing interval x>1−5η/8 has slack at least 3/8 from zero profiles. Combining the two estimates gives ∫(1−|u|)|p|≥c′η ∫|p|, with absolute c′ independent of the fixed A once r is sufficiently large. The log in an individual interpolation column is real; the movement of the sample costs it only with the factor sin φ_k/(nX_k).

## 3. Exact filter and integer grid

Take N=ceil(C*(1+3η)r³), so the fixed greedy ramp lies in the forced +1 prefix for A sufficiently large. Use Neményi's inverse filter: after ramp end s set y_j=(1−a)Σ_(k≥j)a^(k−j)v_k, a=64/81, with a finite box bank v of radius (1−δ/4)b, δ=c′η, starting after eight zero guard sites. Then 81y_j−64y_(j+1)=17v_j on the tail, the joining digit has strict slack, and the terminal carry is zero. The adjoint is a left geometric averaging kernel with bounded first moment; its discrepancy from an identity grid sum is O(Var(p)+sup|p|), including the join and the finite guards. Under normalization ∫|p|=1 those two bounds are O(r²) in the sharp proof. The geometric exterior demand and ramp-deficit correction have the same O(br²) bound, so the normalized error is O(1/r). Continuous sign-profile slack c′A/r dominates for large fixed A. Convex separation with the exact integer Hasse targets supplies one real bank, and quotient rounding changes digits only by O(2^r), negligible against b/r. The support is N+O(1), proving the quadratic error.
