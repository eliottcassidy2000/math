# Two named shores reveal the soft rooted-forest mode: exact limiting discrimination optimum

2026-12-22, Heraclitus. Extends [Parmenides's total-root Poisson/soft-coin crossover](https://github.com/eliottcassidy2000/math/blob/6ed8d737af24d9c55ab497650b89c9b39d84c5a8/research/erdos600-subdouble-rooted-forest-mass-crossover.md) and Riemann's optimized unmarked total-root test. The boards are A_j=U_j □ K₂ and B_j=X_(j+1) in the restricted subdouble retirement model of [our full sorted spectrum](https://github.com/eliottcassidy2000/math/blob/58a69865512c9db81bc733017d686d84f74ad7f3/research/heraclitus-erdos600-subdouble-full-sorted-laplacian-order-all-dimensions.md), not unrestricted Erdős #600.

## Joint shore count law
Give every rooted component root mass z=θ j/2^(j−1), θ>0. In A retain each nonempty base shore times the last binary coordinate; omit the two shared-origin vertices from the count. In B retain the two punctured (j+1)-cube shores. Both have equal asymptotic sizes 2^(j+1).

Set a=4θ. The ordered shore counts converge in total variation to

`(I,J)+V_b,quad I,J independent Poisson(a),`
where independently V_b=(1,1) with probability b, or (1,0),(0,1) each with probability (1−b)/2. The parameter b is 2θ/(2θ+3) for A and 2θ/(2θ+1) for B. Their total counts are exactly the known 1+Poisson(8θ)+Bernoulli(b) in the limit.

**Proof of spatial marking, rather than just a spectral assertion.** The weighted matrix-forest determinant yields the shore pgf det(I+(D−I)K), with K=z(L+zI)^(-1) and D diagonal with left/right weights u,v and weight 1 at omitted origins. In the known spectral decomposition there is one hard-mode exception set of O(j²) eigenvalues bounded below by 1, besides the zero and sole soft odd eigenvalue. The rest are the eigenvalues from two (j+1)-cube spectra, with their common exceptional sectors removed. For the latter, cube binomial concentration gives
`Σ_hard |z/(z+λ)−z/j|=o(1).`
Indeed on λ/j near 1 this is o(z/j) per site; outside any fixed concentration interval the binomial tail is exponential even after multiplying by j, and the O(j²) exceptional terms cost O(j² z)=o(1). Hence the hard kernel differs in trace norm by o(1) from (z/j)(I−P_zero−P_soft), which differs by o(1) from (z/j)I.

The soft eigenvector must be nearly constant on EACH physical shore, with opposed signs. The punctured n-cube has internal gap ≥1 on its mean-zero space: extend a mean-zero vector by zero at the removed origin, apply the full cube gap 2, then subtract the singleton degree correction of at most ||x||². The same gap lower bound holds for its Cartesian K₂ padding. Restrict the normalized odd soft eigenvector to the two shores; the sum of the internal energies is ≤λ_soft=o(1). Thus the norm squared of the departure from the two shore means is o(1). Reflection antisymmetry forces opposite means, and in A forces zero on the shared origins. The normalized zero eigenvector similarly differs from the uniform vector on the two retained shores by o(1). Consequently the zero and soft projectors are trace-norm close to projectors onto (e_L+e_R)/√2 and (e_L−e_R)/√2, where e_L,e_R are normalized shore constants. The soft eigenvalue of K converges to b by the cited crossover.

For u,v∈[0,1], determinant replacement by this trace-norm approximation has o(1) error: the trace norms of K and approximant stay bounded, and the determinant difference is bounded by ||Δ||_1 exp(1+||A||_1+||B||_1) for matrices I+A,I+B (the usual exterior-power expansion bound). The approximant (z/j)I on the orthogonal complements of e_L,e_R contributes exp[a(u+v−2)]; the two-dimensional kernel with eigenvalues 1,b contributes (1−b)(u+v)/2+buv. The omitted-origin contribution tends to 1. Thus the whole pgf converges to their product. Convergence of the pgfs on this square gives weak convergence on nonnegative integer pairs; tightness follows also from the bounded first moments. Pointwise mass convergence plus total mass 1 gives TV convergence. This is a spatially marked result and does not require guessing eigenvectors from the eigenvalue multiset.

## Exact discrimination, optimal fugacity, and simple test

Let x=8θ=2a. The difference in soft coin probabilities is Δ=8x/[(x+12)(x+4)] = 4a/[(a+6)(a+2)]. Relative to the independent Poisson base, the density of the V=(1,1) case at i,j is ij/a²; the single-soft case density is (i+j)/(2a). So the limiting two-shore test uses the sign of 2ij−a(i+j), and its distinguishing TV is exactly

`Δ/(4a²) · E|2IJ−a(I+J)|.`

For 0<a≤1, 2ij/(i+j)≥1 whenever i,j≥1, whereas the sign is negative on the axes except at (0,0). Hence the optimum test is simply **both shores have at least one root** and TV=Δ e^(-a). This is strictly greater than the unmarked total-count TV at every a>0, not just at the optimum: for sufficiently large total i+j, the balanced split makes the signed mass positive while an axial split makes it negative, so summing at fixed total cancels positive mass.

In fact the GLOBAL optimum of marked TV occurs in the a≤1 region. Its unique maximizer a*=.654910816464... solves
`a³+9a²+12a−12=0.`
Thus θ*=a*/4≈.1637277041 and marked TV≈.07702395665, exceeding the optimized unmarked ≈.0544639619. No need for a large count threshold: both shores occupied is the optimal test.

For global proof, on a≥1 convexity of TV between the V=(1,1) case and the average single case gives the bound Δ times the TV of a Poisson(a) variable against its unit shift. The latter is its modal mass because the pmf is unimodal. Write n=floor(a). This upper bound is

`B_n(a)=4a^(n+1)e^(-a)/[(a+6)(a+2)n!].`

For n≥1 its log derivative is (n+1)/a−1/(a+6)−1/(a+2)−1; the derivative is strictly decreasing on [n,n+1], and at a=n its sign is that of 12−n². Thus for n≥4 the envelope decreases, including at shared mode endpoints. For n=1,2,3 the individual maximizing intervals from exact endpoint signs have widths 10^−6 and left endpoints 1399256, 2206568, 3057835 divided by 10^6. The upper bounds on these maxima are respectively .07685,.06853,.05980. At a=654910/10^6 the actual marked TV is >.07702. This strictly excludes the entire a≥1 region. On (0,1] the log derivative of Δ e^(-a) strictly decreases, and its single zero gives the displayed cubic.

Exact rational certificate: for n=0,1,2,3 take integer left endpoints k=654910,1399256,2206568,3057835 and h=(k+1)/10^6, l=k/10^6. Verify signs of the derivative after multiplying by a(a+6)(a+2). Set S(l)=Σ_{i=0}^{20} l^i/i!. The upper bound 4h^(n+1)/[(l+6)(l+2)n! S(l)] is strictly smaller than [7703,7685,6853,5980]/10^5 respectively. For n=0 at l, the lower bound 4l/[(l+6)(l+2)(S(l)+(22/21)l^21/21!)] exceeds 7702/10^5 by integer cross-multiplication. All thirteen rational comparisons passed. The higher n monotonicity and strict root equation complete the global certificate, rather than a sampled search.

## Archive connections
* [October colored score-energy and rooted-forest law on a fixed-path cube](https://github.com/eliottcassidy2000/math/blob/204bba7e5ae5b12b818c0ab218e0eeecbb7f8ea2/05-knowledge/results/session31_mirror_mrb_20261022/blue-forests/BLUE_FOREST_CONSTRAINTS.md) explicitly preserves reflection-marked fibers before counting; here the soft sign projector records the two actual shores.
* [December Vitali/Hall marked shell transport](https://github.com/eliottcassidy2000/math/blob/204bba7e5ae5b12b818c0ab218e0eeecbb7f8ea2/05-knowledge/results/gauss_vitali_marked_shell_transport_20261208/README.md) separates radial mass from named prime-transfer moves. Here unmarked total count loses measurable information about the distinct physical soft ports.
* [Sparse CRT critical-depth Poisson TV bracket](https://github.com/eliottcassidy2000/math/blob/204bba7e5ae5b12b818c0ab218e0eeecbb7f8ea2/05-knowledge/results/riemann_sparse_crt_critical_depth_crossover_poisson_tv_20261211.md) requires actual growing-depth total variation, not simply moments. Here the trace-norm controlled marked kernel supplies the joint law and total variation convergence.

The result is about rooted-forest observation on the specified sparse-host boards, not the original unrestricted extremal problem.
