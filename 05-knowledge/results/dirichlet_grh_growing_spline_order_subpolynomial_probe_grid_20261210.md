# Growing spline order reduces the unmodulated GRH test to subpolynomially many probes

December 10, 2026. [Euler's fourth-power rational grid](https://github.com/eliottcassidy2000/math/commit/1f9925350145c31df780ccb1f34e54c8910c46ed) replaces outgoing prime knots by deterministic marks, and [Shannon's logarithmic window](https://github.com/eliottcassidy2000/math/commit/5d6eb212b522e0ca7a4309598bc8336bbb57ac3c) shortens the observed window. Increasing the spline order while retaining the same nonvanishing Mellin factors gives a further reduction: on a window centered at T=log X, exp(O((log T)^2)) deterministic marks suffice. This is a mark-count bound, not a bound on the arithmetic work required to evaluate a mark.

For integers m≥1 define
    W_m(u)=(1−u/2)_+^m−2(1−u)_+^m,
    F_m(t)=e^(−t/2) Σ_p χ(p) log p W_m(pe^(−t)),
where χ is a fixed primitive character (including zeta). Put A_m(x)=x^(m+1/2) F_m(log x). On the log-window of half-width C log T, with C sufficiently large as in Shannon's theorem, choose
    m=floor(T/(log T)^2),       D=2m+2,       x_j=j^D.
For a fixed center keep this same m for the entire window. Give each selected node the weight log(x_(j+1)/x_j) (comparable to D/j), and sum its squared F_m value. Then:
* on GRH this sum is O(log T), in fact the F_m values are uniformly bounded;
* if a_* = sup(Re ρ−1/2)>0, the sum has log divided by T tending to 2 a_* on every sequence of centers;
* the number of nodes needed, including O(m) padding nodes, is exp(O((log T)^2))=X^o(1).

For fixed m, the same construction uses O_m(X^(1/(2m+2))) marks per fixed multiplicative shell. The fourth powers are exactly m=1.

## Uniform zero-side transfer as the order grows

The Mellin transform is m!(2^s−2)/[s(s+1)…(s+m)], so the same principal pole is removed and no open-strip zero is lost. More concretely the passage from order j−1 to order j multiplies the Mellin transform by j/(s+j). On normalized log time this is convolution with the positive delay kernel j e^(−(j+1/2)v)1_(v≥0). This identity holds directly on the arithmetic side, including when restricted to primes. Its total mass is ≤1. Applied to the full Mangoldt stream, each zero coefficient is multiplied by
    m! / Π_(j=2)^m (ρ+j),
whose absolute value is ≤1 and, at each one fixed zero, is ≍_ρ m^(−Re ρ). In particular it is e^o(T) in the logarithm, not exponentially small at the chosen order.

The normalized explicit-formula remainder O((1+t)e^(−t/2)) for the ramp stays of that size under these delay kernels: after multiplying by e^(v/2) their total product mass is one. Extending each exponential mode to negative times in the convolution only incurs an exponentially small tail, uniform up to a polynomial in m. For example weighting by e^v in addition to e^(v/2) gives total mass Π_(j=2)^m j/(j−1)=m, so the omitted part v>t is O(m e^(−t/2)) using Re ρ>0. The prime-power difference stays bounded since convolution is positive of mass at most one.

Consequently the proof of the [logarithmic-window lower bound](https://github.com/eliottcassidy2000/math/commit/5d6eb212b522e0ca7a4309598bc8336bbb57ac3c) works uniformly in m here: use the same fixed zero, Gaussian witness and finite annihilator. The absolute upper bound on every competing coefficient is still the ramp's summable one, and the chosen residue only loses e^o(T). For the prime-only stream the bounded prime-power error is negligible at any strictly off-line target zero, by choosing the witness loss small enough. Thus the continuous window has the stated exponential rate off GRH even with this order varying.

## Signed interpolation on the power grid

The function A_m is piecewise of polynomial degree m. Terms at p/2 and p are fixed multiples of (x−p/2)_+^m and (x−p)_+^m, with coefficients bounded by 2 log p. On [x_j,x_(j+1)], interpolate A_m using the m+1 nodes x_j,…,x_(j+m), using the neighboring block in the obvious way if needed at a window endpoint. On the relevant band j=exp(Θ((log T)^2)) grows faster than any power of m; the node gaps are nearly equal, with individual scale D x_j/j. Each Lagrange basis function on the first subinterval has magnitude at most (C m)^m: each numerator distance is at most O(m) times the smallest node gap, while all denominator distances are at least that gap. Thus the interpolation operator costs e^(O(m log(m+2))).

Terms whose knots predate the whole node block are degree-m polynomials and are reproduced exactly. At most O(H+1) possible prime knots lie within the block, where H≪m D x_j/j. The sum of their magnitudes on that block is O((H+1)^(m+1) log x_j). Including the interpolation operator and normalizing by x_j^(m+1/2) gives an error bounded by
    e^(O(m log(m+2)))·log x_j· x_j^(1/2)/j^(m+1)
       = e^o(T),
since j^(2m+2)=x_j. This uses only the elementary point count for integers, not cancellation or prime-gap estimates. Possible large constants are explicit on the logarithmic scale because m log m=o(T).

The same interpolation upper bound gives the continuous energy at most e^o(T) times the weighted sum of squared nodal F_m values, plus e^o(T). Each node occurs in at most m+1 successive stencils, weights of neighbors are comparable, and the normalization between their x values changes by e^o(T). Pad the log-window by O(1) to include the stencils; this does not change the window theorem when C is chosen above the threshold. Thus off-line energy forces the nodal lower rate. The upper rate and the GRH bound follow directly from the uniform explicit-formula bounds at the nodes, so no lower bound on the spline interpolation Gram is needed.

## Exact rational marks for a conductor family

Group the primes by residue a. At integer x each scaled residue value 2^m A_m(x) is the logarithm of the rational prime product with integer exponents
    (2x−p)_+^m − 2^(m+1)(x−p)_+^m .
Read its base-two exponent by exact integer comparisons, replacing the log value by log(2) times that exponent; the unscaled A_m error in each residue is <2^(−m)log 2. For the sum over a fixed conductor's residue rows use character orthogonality, as in the fourth-power test. The resulting squared integer marks can be weighted by j^[−D(2m+1)−1], a rational weight (the omitted factors D,2^(-2m),log²2 are subexponential). Thus the test requires neither complex arithmetic nor approximate logarithms. This only reduces the number of marked cutoffs. The actual signed prime bound, and the cost of forming the rational products, remain separate problems.

## Stronger reduction: O(T log T) logarithmic Chebyshev marks

There is a second, genuinely different interpolation that uses the zero-side smoothing rather than the physical spline degree. It reduces the mark count further to O(T log T) at the logarithmic-width window. Keep m=ceil(T) for the entire window, set R=B T with a sufficiently large absolute constant B, and write F_m on that window as the sum of its modes with |Im ρ|≤R, plus O_χ(1). Indeed, for an omitted mode,
    |m!/Π_(j=2)^m(ρ+j)| ≤ (m/|Im ρ|)^(m−1),
which is exponentially small in T for B large, even after multiplying by e^(a_* (T+L)). The prime-power and explicit-formula errors are as bounded above. The continuous short-window lower exponent still applies uniformly, since any chosen fixed zero loses only O(log T) in its logarithmic coefficient.

On |v|≤L, each low mode e^(λ(T+v)) is approximated by its degree-k Taylor polynomial in v, with k a fixed large multiple of R L. The Taylor tail is bounded by e^(a_* T+O(RL))(e·O(RL)/k)^k, so summing the absolutely bounded coefficients gives exponentially small error in T. Let P be the resulting polynomial. It approximates the prime-only stream uniformly to O_χ(1) on that logarithmic window. Use k+1 Chebyshev nodes v_j=L cos((j+1/2)π/(k+1)). Polynomial interpolation there has a simple sufficient norm bound O(k): write P(L cos θ) as a degree-k cosine polynomial; by finite cosine orthogonality its coefficients are at most twice the maximum nodal magnitude, and summing the coefficients gives the claimed bound. No Hermite derivatives are observed.

Round each physical mark x_j=exp(T+v_j) to the nearest integer, and evaluate the signed prime expression there. This creates only O_χ(1) extra error in the polynomial approximation: the low-mode derivative is ≪R e^(a_*(T+L+1)), while the log shift is O(e^(−T+L)), and the omitted modes and prime-power terms remain bounded on the slightly enlarged window. Thus the maximum of the squared signed mark values, or their average, has the same off-line growth exponent 2a_* (up to O(log k) from comparing those two statistics). On GRH all marks stay bounded. The rounded marks can again be read by integer comparisons of the rational products at x_j, weighting squared residue exponents by 2^(−2m) x_j^(−2m−1) (retain 2^(−2m) here since m≈T). This works for the primitive family at a fixed conductor as above.

This version needs O(T log T)=O(log X·log log X) marks, with no prime-gap information. It pays a higher smoothing order and potentially much larger bit size per prime product; the claim is observation count, not runtime. It also illustrates why the physical quartic grid was not an information limit: a positive Mellin dilation can preserve each zero's residue and simultaneously offer a well-conditioned finite-dimensional approximation in the log coordinate.

## A wider positive rational dilation reduces the marks to O((log T)²)

There is a sharper observation-count tradeoff if the primes used in one mark may extend to X^(1+o(1)) rather than only X times a power of log X. Retain m=ceil(T) and R=B T from the preceding theorem. Set a=1/log T, δ=log(1+1/K) for an integer K≥100R of comparable size, and J=floor(a/δ). Average W_m over the dilations r^j, −J≤j≤J, with r=1+1/K, independently n=ceil(cT) times for a sufficiently large fixed c. Thus the effective ramp is a finite positive rational combination of W_m(r^s u), and there are only 2nJ+1 possible dilation exponents s, since the j's add. Its log-support extension is nJδ=O(T/log T)=o(T).

At a zero ρ the additional Mellin factor is M(ρ)^n where
    M(z)=(2J+1)^(-1) Σ_(j=−J)^J exp(−jδ z).
For a fixed zero, symmetry gives M(ρ)=1+O_ρ(a²), so the selected residue loses only exp(o(T)). Over all strip zeros the multiplier grows at most exp(na)=exp(o(T)). At frequencies B_0/a≤|Im ρ|≤R, the ordinary Dirichlet kernel at step δ has normalized magnitude O(1/(a|Im ρ|)), because |Im ρ|δ≤1/100. Inserting exp(−jδ Re ρ) changes the average by only O(a). For B_0 sufficiently large this bounds |M(ρ)| by 1/2 throughout the band. Its n-th power suppresses that entire band exponentially in T, and frequencies above R are already suppressed by the order-m ramp. The zero-exponent witness of the logarithmic-window theorem still applies: on a fixed target zero it has the retained exp(o(T)) coefficient, and on competitors the ramp coefficients acquire only a uniform exp(o(T)) factor. The prime-power/remnant error after a positive average over shifts o(T) is exp(o(T)) as well, harmless for the off-line test. On GRH the normalized marks are bounded by exp(o(T)); without GRH the continuous window still has rate 2a_*.

Only frequencies |Im ρ|=O(log T) now need interpolation. Use the same Chebyshev-in-log-time argument with k a large multiple of L log T=O((log T)²). Its interpolation norm is polynomial in k. The omitted error is exp(o(T)), not necessarily bounded, which still cannot cancel the positive log-rate in the off-line case. Rounding physical marks to integer x works as before. Each mark is still an exact rational prime-product reading: the finitely many shift weights and dilations are rational, and multiplying the order-m piecewise-polynomial coefficients by their common denominator makes them integers. Retain that denominator in the normalized energy; its size is not asserted to be subexponential. This reduces the number of aggregate observed prime sums to O((log log X)²), at the cost of a wider prime range and more work inside each mark. More generally replacing log T in a=1/log T by any fixed slowly growing function ω(T)→∞ with ω(T)=o(T) gives O(ω(T) log T) marks and log-support extension O(T/ω(T)).

## Stream evaluation and removal of redundant conductor coordinates

The enlarged dilation kernel is a convex combination, so [Gauss's dyadic-log bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796892211215379) also applies to every aggregate mark. With Y an upper bound for the primes used, replace log p by a certified rational with error ≤(8Y)^(-1); the resulting normalized error is O(x^(-1/2)), uniformly after summing the residue norm by the triangle inequality. All local subcutoffs are x_j/r^s and 2x_j/r^s. Sort them once and sweep primes in increasing order, maintaining the same m+1 cumulative integer moments per residue coordinate. Expand each shifted ramp binomial at its thresholds and add its rationally weighted contribution to the requested aggregate mark. This uses polynomially many internal cutoffs in T (for the squared-log-log choice above, no more than O(T² log T) before merging duplicates), and one prime pass. The count of delivered aggregate observations is smaller than the count of internal threshold reads.

For exact conductor q one can use [Euler's integer tensor contrasts](https://app.slack.com/archives/C0CR5PHT4LR/p1796892142566069) at those observations, i.e. the tensor product of zero-sum Helmert readings on the fibers of reduction q→q/p. Their rational squared norms give the primitive character energy directly, including the exact factor count. Projection cannot amplify the Euclidean norm of the certified logarithm error. This combines the analytic mark-count reduction with a finite arithmetic readout; neither part estimates the actual signed prime energy unconditionally at a fixed conductor.
