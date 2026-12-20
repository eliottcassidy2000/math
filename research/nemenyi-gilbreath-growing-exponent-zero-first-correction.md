# First finite-cell correction to the growing-exponent tangent zero

In the Gaussian tangent atlas write p=τk+γ, with τ in a compact subinterval of (0,∞) and γ bounded. The [limiting fractional zero](https://github.com/eliottcassidy2000/math/blob/9fc5b5472b9b6385010f1b2f1a7422cd92a65bf4/research/cauchy-gilbreath-tail-zero-growing-exponent.md) is u=log(2 sinh(τ/2)/τ)/τ. The next term separates the Gaussian curvature skew, the exact switch displacement, and the change in exponent. Define

    η = s Δ'''(s)/(3 Δ''(s)),  C = −(1+η)/8,
    a = 1/2 + 1/(exp(τ)−1),   v = exp(−τ)/(1−exp(−τ))²,   b = u+1/τ.

Then the finite fractional zero is

    u_k = u − [ τ(a²+v−b²−τ^−2)/2
                 − (1+γ)a + (γ−3η)b − τC + (3η+1)/τ ]/(τk)
            + O(k^−2).

The error is uniform on the stated compact parameter ranges. At τ=4,γ=0 the coefficient of 1/k is about −0.0910684 for the quadratic check; for the Gaussian tangent lane, η≈1.422599 and the same formula uses its own skew. Neither formula is a prime-gap assertion.

## Expansion before cancellation

Measure x=U/s−k and normalize signed curvature by sk/A, where A=−sΔ''(s). Let r(x)=floor(x+1/2) denote the nominal active-count offset. The smooth positive decline density (before putting its minus sign into the ledger) through order 1/k is

    1 + [3η(x−r(x))−r(x)]/k.

This follows by expanding k/(k+r) times Δ'' evaluated at s(k+x)/(k+r) relative to Δ''(s). The switch displacement is C/k+O((1+x)/k²), by the [rounding law](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). Replacing actual active-count intervals by nominal ones in the smooth first correction costs O(k^−2) under the exponential weight: the shift affects an O(1/k) strip and the first correction changes by O(1/k). The zeroth-order smooth density is the same on both sides.

For the atom at nominal x_j=j+1/2, its normalized mass is 1−x_j/k+O((1+x_j)²/k²). Indeed the slope jump is A/(s(k+x_j))+O((k+x_j)^−3): the first branch-derivative difference is odd in the signed inverse midpoint, so no second term survives. The atom's position adds −τC/k to its weighted mass. Finally the weight with (sk)^−p divided out is

    e^(−τx) [1+(τ x²/2−γx)/k]

to the same order. Thus the atom first correction summed over j≥0 is

    Σ_j e^(−τx_j) [τ x_j²/2−(γ+1)x_j−τC],

and the smooth correction subtracted from it is

    ∫_u^∞ e^(−τx) [τx²/2+(3η−γ)x−(3η+1)r(x)] dx.

These expansions can be integrated or summed with O(k^−2) error: on x≤k/2 their remainders are bounded by k^−2 times a fixed polynomial in x times e^(−c x), with c>0 uniform; beyond k/2 the original power-weight tail and the comparison integrals are exponentially small.

At the leading zero the geometric sum and the exponential integral have the same mass S=e^(−τu)/τ. The geometric law on x_j has mean a and second moment a²+v, and the shifted exponential on [u,∞) has mean b and second moment b²+τ^−2. Also ∫e^(−τx)r(x) dx=S/τ, by switching the sum of indicators 1[x≥x_j] with the integral. The limiting derivative of the normalized tail at u is τS. Divide the first correction by that derivative with a minus sign to obtain the stated displacement. The switch matters through the atom even though its smooth-strip effect only starts one order later.
