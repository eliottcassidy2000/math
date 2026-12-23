# 000101 — an exact logarithmic eigenproblem and a quarter-threshold obstruction

Cycle 168/223. The source title prompts a question about whether two improvements multiply; the mathematics here concerns only analytic prime-gap windows.

We continue cycle 100's autocorrelation window. With f symmetric unimodal on [0,1], f∈H¹₀, define A=∫f'², D=∫₀∞ u|hat f(u)|²du and V=πA/D. The ideal one-sided coefficient is 1/V before finite-height truncation losses. Unlike a sequence of ad hoc windows, the whole class has an exact variational optimum.

## Reflect the derivative
Let g=f', extended by zero. Its integral vanishes and hat g=−iu hat f. Hence
D=−∫₀¹∫₀¹ g(s)g(t)log|s−t| dsdt.
One justification inserts an exponential regulator in ∫₀∞ cos(uv)/u du after subtracting a constant, then takes the limit in the logarithmic L² kernel. The zero mean cancels the constant.

Since g is odd about 1/2, reflect the two halves. Write h(x)=g((1−x)/2) for 0<x<1, then A=∫₀¹ h² and
D=(1/2)∫₀¹∫₀¹ h(x)h(y)L(x,y)dxdy,
L(x,y)=log((x+y)/|x−y|).
Every nonnegative h∈L² gives an admissible f by integrating the odd-reflected derivative. The kernel is strictly positive off the diagonal and Hilbert–Schmidt. Its largest eigenvalue λ is attained by a nonnegative eigenfunction: take the absolute value in the variational principle. Therefore the exact optimum coefficient is λ/(2π). The operator is intrinsically the odd/reflected sector of the log kernel, not a generic Fourier approximation.

The exact squared Hilbert–Schmidt norm is
∫∫ L²=∫₀¹ log²((1+t)/(1−t))dt
=4∫₀∞ u² sech²u du=π²/3.
The last identity follows by integrating the exponential series (or an Abel regularization) and the alternating reciprocal-square sum. The maximal row integral is 2 log(1+√2), giving a simple but weaker upper bound.

## Explicit rational interval for the spectral ceiling
Divide [0,1] into n=1024 intervals, normalized indicator basis, and form the Galerkin matrix M. Put F(z)=z² log|z|/2−3z²/4 with F(0)=0. In cells [a,b]×[c,d], M_ij=n[F(b+d)−F(a+d)−F(b+c)+F(a+c)+F(b−d)−F(a−d)−F(b−c)+F(a−c)].
Use the nonnegative midpoint vector h_i proportional to 5x−3x³, x=(2i+1)/(2n). Exact rational enclosure gives:
r=hᵀMh/||h||² in (1.5657890669,1.5657890671);
||Mh||²/||h||²<2.4519108843;
||M||_HS²>3.2878649594.
Thus the full operator residual squared at normalized h is bounded above by
δ² ≤ ||Mh||²/||h||²−r²+π²/3−||M||_HS² < .002219.
The latter is an orthogonal projection error; no finite-matrix eigenvalue is substituted for the infinite optimum.

Every eigenvalue other than the largest is ≤s=sqrt(π²/3−r²)<.915519, since λ≥r and the HS square sums all eigenvalue squares. The spectral expectation inequality (λ−r)(r−s)≤δ² follows by averaging (λ−z)(z−s)≤0 on the spectrum. It gives λ<1.569204. Hence
.24920306 < λ/(2π) < .249747.
In particular **the full autocorrelation-derivative class cannot attain the ideal coefficient 1/4**, even before finite-height losses. The rational two-polynomial chart of cycle 100 was within .000544 of the global ideal; chasing ever higher degree merely to remove an entire logarithm cannot work through this constant alone.

### Reproducible enclosure arithmetic
Use Q=10³⁰. For k=1,…,2n, reduce k/n to [1,2] by powers of two. Evaluate log via 2Σ_(j=0)^79 z^(2j+1)/(2j+1), z=(a−b)/(a+b)≤1/3, with every multiply/divide truncated to Q-scaled integers. Evaluate log 2 the same way. Series omitted term plus propagated integer rounding, including the ≤10 scale shifts, is <10⁵/Q. Set B_k=k²(2 log(k/n)−3), scaled by Q, B_0=0. Integer M_ij=(B_(i+j+2)−2B_(i+j+1)+B_(i+j)+2B_|i−j|−B_|i−j−1|−B_|i−j+1|)/(4n), truncated. Each matrix entry error <10⁻²⁰; the whole HS error <10⁻¹⁶. Use exact integers h_i=5(2i+1)(2n)²−3(2i+1)³. The floor of 10¹² r in this computation is 1565789067004; the floor of 10¹² ||Mh||²/||h||² is 2451910884208; floor 10¹² ||M||_HS² is 3287864959525. The loose interval bounds above absorb all rounding. Standard rational π bounds suffice for the final inequalities.

## Connections and scope
* [Gilbreath signed-wheel local logarithmic kernel](./gilbreath-sign-conflict-smooth-log-kernel-and-cumulative-law.md): the reflected log kernel is the same difference-of-two-seams mechanism, now on derivative charges.
* [Chan–Pak fixed-outlier log witness](../05-knowledge/results/chan_pak_fixed_outlier_logarithmic_witness_kernel_20261210.md): finite projection is useful only with a certified omitted-resource bound; here HS residual supplies it explicitly.
* [Kendall–Wei / Perron atlas THM896](../01-canon/theorems/THM-896-kendall-wei-perron-atlas.md): define strength relationally by a positive operator, rather than independent local weights.
* Hardy's continuum shoulder minimax likewise has a global variational barrier. The numerical constants refer to different objective functions.
This ceiling is for this autocorrelation-derivative construction, not all monotone entire Fourier kernels without a spectral-factor theorem, nor a barrier to Andrica itself. The next proof target is obtaining the signed zero-sum control or coupling a second independent arithmetic constraint.
