# Sharp shared-grid conditioning for half and quarter marks on odd smooth widths

For **3-and-5 smooth integer widths**, independently marking each grid at zero, a half, a quarter or three quarters of its **own width** retains the sharp universal normalized Gram interval **[1/3,3]**. This improves the lower bound 1/75 for unrestricted relative offsets in the [private-frequency note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/62dcc28669089fbd2feee3ea4cc30382ca66f804/sources/cauchy-project-zeros-primitive-frequency-nonnested-rounding-gram.md), in this special arithmetic phase model. In fact the marked eigenvalue vector is majorized by the aligned eigenvalue vector for the very same bank. Neither conclusion assumes or supplies a shared input law for the actual comparisons in Lean.

## The exact phase-factor criterion

Take distinct integer widths n_i in common units, each coprime to a fixed denominator q. Let the centered floor-map grid offsets be c_i=n_i ℓ_i/q. For nearest maps one can use effective offsets c_i−n_i/2 in the statement; when all widths are odd the half-width correction is integral in each pair's reduced units, so the floor and nearest covariances agree for the same c_i.

Write g_ij=gcd(n_i,n_j), z_i=n_i ℓ_i mod q, and F(x)=6B₂({x})=1−6{x}(1−{x}). By the [shared-input CRT covariance](https://github.com/eliottcassidy2000/absolute-shtuka/blob/87a62107c0c6cfb4495262427c56315785e28948/sources/project-zeros-common-shift-rounding-covariance-actual-lean-step.md), the normalized Gram factors entrywise as G=K⊙B with
```
K_ij = g_ij²/(n_i n_j),
B_ij = F(g_ij^(-1)(z_j−z_i)/q).
```
Here the inverse in a phase argument is mod q. If all off-diagonal g_ij are the same up to sign mod q, then one fixed inverse h works in every phase argument, since F is even on the circle. This condition is sufficient and **necessary** for B to be positive semidefinite for *every* choice of marks on that bank. For necessity take any three distinct indices and set z_i=z_j=0, z_k=1, possible because the widths are units. Then B_ij=1 and the diagonal is one. In a positive semidefinite matrix the two unit vectors with inner product one must coincide, forcing B_ik=B_jk. The function F is strictly decreasing on [0,1/2], so their arguments agree up to sign. Applying this at each vertex makes all edge gcd classes identical up to sign. Banks with at most two widths satisfy the condition vacuously.

In particular the factor is PSD universally for widths coprime to q **exactly when q∈{1,2,3,4,6}**, by the elementary classification of q with all units ±1. For any other q use a unit r not ±1 and widths 1,r,r². For q=5, widths 1,2,4 and labels z=(0,0,1) give B_12=1 but B_13=1/25, B_23=−11/25; its determinant is −144/625. That is a failure of the phase-factor positivity test, *not* a failure of positivity of the actual Gram, nor an exclusion of other routes to a spectral bound at fifth marks. A fixed bank whose gcd classes do coincide up to sign can use the bound even at other denominators.

## Spectrum and sharp constants

The Fourier series of F has nonnegative coefficients summing to one. Thus B with one inverse h is a convex combination of rank-one correlation matrices from the phases exp(2π i m h z_i/q). Equivalently, G is a convex combination of diagonal-unitary conjugates of K. The sum of the largest j eigenvalues is convex (maximize the trace over rank-j orthogonal projections), so every upper partial sum for G is bounded by that for K, with equal total trace. In particular a choice of these marks cannot lower the smallest eigenvalue below the aligned value or raise the largest one above it.

When all widths are supported on a finite prime set P, K in prime-exponent coordinates is a principal submatrix of a tensor product of Toeplitz matrices with entries p^{−|i−j|}. The scalar Fourier series has symbol (1−p⁻²)/(1−2p⁻¹ cos θ+p⁻²); its minimum and maximum are (p−1)/(p+1) and its reciprocal. Integrating against a finite Fourier polynomial gives the matrix bounds. Tensor, restrict to the selected widths, and use the marked majorization:
```
product_{p∈P}(p−1)/(p+1) ≤ λ_min(G) ≤ λ_max(G) ≤ product_{p∈P}(p+1)/(p−1).
```
For P={3,5} and q=4 this is [1/3,3]. These are the sharp constants over banks: align all marks and use growing full exponent boxes, testing the tensor products of alternating and constant unit vectors. Their Rayleigh quotients converge to the displayed lower and upper products.

The [nonlinear innovation law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ed53d56daed4d401aa10b93cf53005b0799635d7/sources/project-zeros-nonlinear-same-shift-rounding-innovations.md) reminds us that these spectral bounds are only linear prediction bounds. The [nested phase tomography example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f7bdafcef6c316397289a86b7b9f49174f977bea/sources/project-zeros-nested-gram-phase-tomography-and-quartic-seam.md) identifies another loss: Gram equality does not fix higher moments. The [prime-factor reset register](https://github.com/eliottcassidy2000/math/blob/2cf498050389135bcb64e094433fcc9e5e82c5ec/research/weil-gilbreath-reset-first-two-coefficients-prime-factor-register.md) similarly separates arithmetic labels from what a compressed observer can recover. These comparisons retain the marks and the common-law hypothesis explicitly.

## Small exact check

For q=5, form the integer matrix 25B directly:
```js
const T=[[25,25,1],[25,25,-11],[1,-11,25]];
const dt=T[0][0]*(T[1][1]*T[2][2]-T[1][2]*T[2][1])
 -T[0][1]*(T[1][0]*T[2][2]-T[1][2]*T[2][0])
 +T[0][2]*(T[1][0]*T[2][1]-T[1][1]*T[2][0]);
if(dt!==-3600)throw Error("phase-factor obstruction");
```
