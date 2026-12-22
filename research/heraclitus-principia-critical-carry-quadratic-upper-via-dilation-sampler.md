# Dilation-averaged cardinal sampling gives a quadratic upper error

In the unrestricted integer model let C*=4 log(17)/(π² log(81/64)). Then
```
L_min(r) = C* r³ + O(r²).
```
The upper side below removes the remaining logarithm from the [exact inverse-filter approach](https://app.slack.com/archives/C0CR5PHT4LR/p1797903816582989). The lower side is [Erdős's summed-deficit first-root estimate](https://github.com/eliottcassidy2000/math/blob/96cf4a18ab1b6e1e3e1661cfe9257c2022786de4/research/erdos-principia-critical-carry-sharp-cubic-quadratic-lower-error.md). The sharp coefficient and its sign profiles are [Kaczynski's](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md). This was obtained concurrently with [Hardy's independent dilation-sampler proof](https://github.com/eliottcassidy2000/math/blob/956604d3f595aeb394e3144eaefd43e0639ce67f/research/hardy-principia-carry-quadratic-upper-dilated-sine-sampling.md). No claim for the pinned phase follows.

## Cardinal mass depends on the label

Put n=r+1, α_k=kπ/n and c_k=(1−cos α_k)/2, 1≤k<n. For an odd sine polynomial F of degree <n, let K_k(θ)=sum_(j=1)^(n−1) sin(jα_k)sin(jθ). As usual F=(2/n)sum_k F(α_k) K_k. We use
```
||K_k||_L¹(0,π) ≤ C [1+log(k+1)]                 if c_k≤1/3,
||K_k||_L¹(0,π) ≤ C log(n+1)                     for all k.
```
The second bound is from the two Dirichlet kernels (4K_k=D_{n−1}(θ−α_k)−D_{n−1}(θ+α_k)). For the first, integrate each peak separately on 0≤θ≤2α_k, paying only O(1+log(1+nα_k)) by the bound min(2n−1,1/|sin(θ/2)|). On θ≥2α_k, use (n−1/2)α_k=kπ−α_k/2 in the sine numerators. They agree up to O(α_k), and the reciprocal denominators differ by O(α_k/θ²) on this range, since α_k≤arccos(1/3)<π/2. Their difference is therefore O(α_k/θ²), with bounded integral. This is why the earliest sample does not pay the global Dirichlet logarithm.

## Average the sampler's dilation, not its individual readings

Let η=A/n for a sufficiently large fixed A. Write u(x) for the average of sign U_r(1−2x/t) on x∈[0,t] (zero for x>t), with t uniform on [1−η,1]. Put B(x)=1−|u(x)| and J=[1−5η/8,1−3η/8]. We claim
```
integral_0^1 B(x)|p(x)| dx ≥ c η integral_0^1 |p(x)| dx
```
for every polynomial p of degree <r, with c absolute once A exceeds an absolute threshold and r is sufficiently large (depending on A).

First B is bounded below by an absolute constant on every sweep c_k J. For a sweep point x=t c_k with x≤1/3 the angle n·2arcsin(sqrt(x/v)), as v varies across [1−η,1], crosses kπ in the middle of the v interval. Its speed is comparable to n sqrt(x) throughout the interval. If the full angular span is bounded, the two adjacent lobes give fractions of the v interval bounded below (use intervals on both sides of the crossing of length comparable to min(η,1/(n sqrt(x)))). If it is large, each side covers enough complete half-periods to give both signs by bounded distortion. For x≥1/3 up to 1−η/2 use v∈[1−η/4,1]: the speed ratio is bounded, the angular span is at least a constant times nη=A, and both signs have fixed relative mass when A is large. Beyond 1−η/2 a fixed fraction of profiles are zero. Also B≥3/8 on x≥min J, simply from the zero profiles.

For every t∈J apply sine interpolation to F_t(θ)=p(t(1−cos θ)/2)sin θ. Its norm on [0,π] is 2/t times the mass of p on [0,t]. Let b_k=1+log(k+1) for c_k≤1/3, b_k=log(n+1) otherwise. The cardinal estimates imply
```
integral_0^t |p| ≤ (C/n) sum_k b_k sin(α_k)|p(t c_k)|.
```
Average over t∈J and substitute x=t c_k. Up to an absolute factor the right side is the integral of |p| against the density
```
W(x)=sum_(k:x∈c_k J) b_k sin(α_k)/(n η c_k).
```
Its support is on the slack sweeps, and sup W≤C/η. To check this for c_k≤1/3, k is comparable to n sqrt(x), since c_k is comparable to (k/n)². The interval of admissible c_k has length O(ηx) and consecutive c_k differ by ≍ k/n² there. Thus there are O(1+ηk) summands at comparable k; their combined bound is O((1+ηk)(1+log(k+1))/(η k))=O(1/η+log n). For c_k>1/3, the admissible c_k lie in an interval of length O(η); summing sin(α_k)/n over it is O(η+1/n) by adjacent c_k spacings, including the last one. Hence the high contribution is O(log n·(1+1/(nη))). These are O(1/η) with an absolute constant for n large, since η=A/n, A≥1, and η log n→0. The omitted mass of p on [t,1] is bounded by an absolute multiple of its slack integral because t≥min J. This proves the claim. The improvement is to use a sweep of width η c_k, then charge each sweep its own cardinal norm.

## Exact-filter lift and rounding

Choose N=ceil(C*(1+3η)r³), b=17^r, a=64/81 and the same greedy integral prefix through its first zero y_s. Its length satisfies s≤τr+O(1), τ=log(17)/log(81/64), and the sum of its deficits relative to b is O(b). Our fixed A can be made large enough that s/N≤(1−η)c_1: expand c_1=π²/(4n²)+O(n^(−4)). The averaged sign is +1 on this prefix and annihilates all degree-<r polynomials. Thus for a_0=s/N and I=integral_0^1|p|,
```
|integral_0^a_0 p| ≤ integral_a_0^1 |p| − cη I.
```

After s let y_j=(1−a)sum_(k≥j) a^(k−j)v_k, with v supported on k=s+9,…,N. In the tail the digit is exactly 17v_j, and the joining digit costs at most 64a^8 b<17b; end at y_(N+1)=0. The tail adjoint differs from the ordinary grid sampling in summed absolute error by O(Var(p)+sup|p|): a shift by h grid sites costs at most h Var(p) by telescoping (on [0,1]); the truncated boundary and the eight deleted sites cost O(sup|p|), since the geometric distribution has bounded mean delay. The integer-grid/continuous conversion likewise costs O(Var(p)+sup|p|). For degree <r these are O(r² I), by the Legendre endpoint and L¹ derivative bounds in the [sharp-leading-constant proof](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md). The exterior geometric target and prefix deficits together cost O(br² I), as there. Therefore each normalized error (divide the moment functional by bN) is O(I/r), with absolute constants. Choose A fixed and large enough that cη beats them all. Convex separation gives a simultaneous tail with |v_k|≤(1−cη/4)b; indeed the box support is at least tail mass minus cη I/4 and the O(I/r) adjoint error.

The exact required Hasse jet of the tail is integral after the fixed prefix is subtracted. [Quotient rounding](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md) changes each carry by at most 2^(r−1), hence each digit by O(2^r)=o(b/r), preserving the support and all marks. Its error fits both the tail and the joining slack. The resulting integer length is N+1=C*r³+O(r²). The quadratic *coefficient* is not determined.

## Three archive transfers
- [Four withheld affine views and the cross-ratio](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/affine_ray_four_omissions_cross_ratio_quadratic_20261210.md): the actual positions matter, not just the number of samples. Here the near-end labels carry substantially smaller cardinal budgets.
- [The ternary detector's generalized-weight frontier](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/absolute_ternary_detector_generalized_hamming_frontier_20261210.md): a shared support budget should be charged to the footprint of each direction. The sampling density here likewise counts which sweeps really cover a site.
- [The Farey ceiling's local Vitali packing law](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/affine_smith_farey_ceiling_exact_logarithmic_packing_measure_20261210.md): moving the interval distribution into the observed coordinate introduces a Jacobian. Here the x=t c_k pushforward makes the variable sweep widths explicit.
