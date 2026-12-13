# One rational scalene precision curve recovers marked block shapes

In the [equilateral inverse](https://github.com/eliottcassidy2000/math/commit/c372676a6888dd9e69b2822595041d59dbd1f442), the full marked two-error reliability curve recovers each block area, but not the two side lengths separately. One change of placement repairs this loss. Given the inner dimension j and total retained area S, a single explicitly chosen **rational scalene placement** makes that curve determine the multiset of *ordered* pairs (row width, column width) for arbitrary positive integer paired blocks. It still cannot recover their positions or registrations within the ambient rows and columns.

This is an inverse within the [block-masked matrix reliability model](https://github.com/eliottcassidy2000/math/commit/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2), which invokes the [two-error tensor preprint theorem](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269ca/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L305). It is not a numerical stability claim or a gluing theorem without a placement and size mark.

## The geometry writes the two widths into one integer

Normalize half-perimeter Δ=1 and assume S≥2 (the case S=1 is trivial). Set m=⌊log₂S⌋+1, and use side lengths
[
 a=1/2,\qquad b=1-1/(2m),\qquad c=1/2+1/(2m)
]
for the row wire AC, column wire BC, and inner wire AB, respectively. If m=2 the last two lengths happen to coincide; the same inverse works, or use m=3 to make all three sides different. All sides are below the half-perimeter, so this is a nondegenerate triangle. For a block (u_i,v_i),
[
 p_i=u_iv_i/S,\qquad w_i=a\log_2u_i+b\log_2v_i+c\log_2j.
]
Thus its affine spectral coordinate is
[
 X_i=w_i-\log_2p_i
   =C_0-\frac{1}{2m}\log_2(u_i^m v_i),
 \qquad C_0=c\log_2j+\log_2S.
]
The integer N_i=u_i^m v_i determines u_i and v_i separately. Indeed v_i≤S, so for every prime ℓ its valuation in v_i is strictly less than m. Quotient and remainder on dividing v_ℓ(N_i) by m give exactly v_ℓ(u_i) and v_ℓ(v_i). This also explains why the row and column order does not disappear from the tilted probability.

## Inverting the curve and counting exact samples

Let R(η) be the full reliability curve. Its conjugate
[
 F(\lambda)=\sup_{\eta\ge0}(R(\eta)-2\lambda\eta)
 = (1+\lambda)\log_2\sum_i p_i 2^{X_i/(1+\lambda)}
]
follows by the finite entropy maximization, including saturation at λ=0. The entire curve therefore determines the finite law of X with atom masses p_i summed over equal atoms. Alternatively let K be the number of distinct block shapes, take h=1/(2K), and sample at 1/(1+λ_ℓ)=ℓh, for ℓ=1,…,2K−1. Subtract C_0 from the conjugate value, divide by 1+λ_ℓ, and exponentiate in base two; equivalently the moment is \(2^{\ell h(F(\lambda_\ell)-C_0)}\). With zeroth moment 1, these are the first 2K−1 moments of the atom nodes z_i=N_i^(−h/(2m)). The K×K Hankel matrix of moments 0 through 2K−2 is positive definite (Vandermonde with positive weights). Solving its recurrence recovers the annihilating polynomial, its K distinct roots recover the nodes, and a Vandermonde solve recovers the masses. This is the usual exponential-sum inverse applied after reconstructing the conjugate; it is a statement about exact conjugate samples, not arbitrary noisy samples of the original curve.

With the recovered integer N_i in hand, quotient/remainder in prime factors decodes the two ordered widths. Divide a recovered atom mass by u_iv_i/S to obtain its integer multiplicity. The operation does not distinguish two masks with the same shape multiset but different address assignments.

More generally, for all normalized placements outside a countable set of ratios (Δ−a)/(Δ−b), the same injectivity holds for every size: any collision of two distinct integer pairs imposes at most one ratio by taking logarithms. The rational placement above removes the need to pick a generic real number when S is known.

## Same areas and ranks, but different marked shapes

With output width 10 and the same inner width j, compare the five block lists
[
 \{(1,2),(3,2),(1,2),(2,3),(3,1)\},
 \qquad
 \{(2,1),(2,3),(1,2),(2,3),(3,1)\}.
]
Both have area multiset (2,2,3,6,6), row and column totals 10, and cut ranks (10j,10j,19). Their entire equilateral curves agree. Neither list is a global transpose of the other. At S=19 the choice m=5 gives address-code multisets (2,2,96,243,486) and (2,32,96,96,243). The corresponding atomic laws differ, so the stated scalene geometry distinguishes them exactly.
