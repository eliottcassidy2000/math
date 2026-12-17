# A Pell mark resolves the half-phase boundary on the cosine grid

The [half-phase density law](https://github.com/eliottcassidy2000/math/blob/972ec3a0f827db97c847ab40f6f25dda209066cb/research/hardy-artin-resonance-grid-no-blank-half-and-phase-law.md) leaves the shrinking window at θ={√2 N}=1/2 unclassified. In its exact two-bin cosine observation model, suppose B comparable to N², Bλ=3+O(B⁻¹), and write the normalized [Stieltjes expansion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9f5665d90ee2ecc1e86f63e8361cdb07195576b0/research/artin-stieltjes-finite-frequency-shift-of-blank-threshold.md) as

    F₀(x)=x+O(N⁻⁴),    F₁(x)=x²−ρ x³/N²+O(N⁻⁴)

in C², where ρ is γ times (N/Ω)² for the fixed normalization of the cutoff. Take any sequence with odd m, N→∞ and fixed integer d=m²−8N². Such sequences have θ close to 1/2. The integer optimum has:

* **z=B/(3√2 N)+O(1)** when d<3+2ρ;
* **z=O(1)** when d>3+2ρ.

The equality case is not asserted. Constants may depend on the fixed d, model and scale bounds. Both strict cases occur on infinite Pell sequences: start with (m,N)=(1,0) for d=1, or (m,N)=(m₀,0) for a sufficiently large odd m₀, and multiply m+N√8 repeatedly by 3+√8. This is a sparse boundary-layer result, not a correction to the phase density.

## Compare the two positive brackets

Let U be the larger of the two grid sites bracketing x=1/2, L the smaller. The Pell identity gives N(θ−1/2)=−d/(8√2)+O(N⁻²). Expanding (N/j)² on the two brackets gives U−L=1/(√2 N)+O(N⁻²) and

    U+L−1 = (3−d)/(8 N²) + O(N⁻³).

For H(x)=F₀(x)F₁(1)−F₁(x)F₀(1), the finite kernel gives H=x(1−x)−ρ x(1−x²)/N²+O(N⁻⁴). Hence

    [H(U)−H(L)]/(U−L) = (d−3−2ρ)/(8N²)+O(N⁻³).

The kernel and the Pell mark thus compete at precisely the same order. Strict concavity rules out any further contender.

## If L wins: the burst survives integer optimization

The free dual h=1−2H/H(L) has contacts at 0,L,1. The relaxed positive blank count is S[1−F₀(L)/F₀(1)]/2−1/λ, S=B+1/λ, which is B/(3√2 N)+O(1) and is positive for large N. Rounding those quotas makes the excess in normalized variance O(B⁻²). Use the [nonnegative dual slack identity and first-order residual](https://github.com/eliottcassidy2000/math/blob/d4cb44e5bd105a16f59a70f0733873b916b5c297/research/hardy-artin-resonance-grid-square-root-blank-burst.md) for any exact optimum. As in that proof, the limiting information is nonsingular and very small positive sites can be moved to the true blank to improve the variance; they therefore do not occur. Every other off-contact site except U has dual slack at least a constant times N⁻², so there are O(1) such reads. At U the strict comparison gives slack of order N⁻³, allowing O(N) reads, not just O(1).

The extra reads do not destroy the blank count: replace the U rows by L rows in the dual-weighted information vector Mq, retaining the count. Each change in g(x)h(x) is O(N⁻¹), so the total normalized change from O(N) such reads is O(B⁻¹). The O(1) other reads also contribute O(B⁻¹). Thus the residual b−(bᵀq)Mq=O(B⁻¹) and the independent rows at 0,L,1 still force the blank fraction to within O(B⁻¹) of its relaxed value. Multiplying by S establishes the burst formula.

## If U wins: use the constrained two-bracket dual

Interpolate the dual h at L,U,1 with values −1,−1,+1 and put δ=1−h(0). As in the half-phase proof write h=h(0)+δ F₀(x)/F₀(1)−D H(x), where D=8+O(N⁻¹). The equality at L and U gives

    δ=(d−3−2ρ)/N²+O(N⁻³)>0.

The constrained relaxed signal quotas on the two interior sites are positive: offset and first-regressor cancellation require their mean normalized F₀ value to be (Bλ−h(0))/(Bλ+h(0))=1/2+O(N⁻²), strictly inside the two brackets. Strict convexity supplies the feasible dual and its exact relaxed loss with zero physical blanks. Rounding these three signal quotas costs O(B⁻²) in normalized variance. Each physical blank instead raises the dual lower bound by a constant times δ/B, hence by order B⁻²; any integer optimum can use only O(1) such reads. This conclusion allows arbitrary alternative resonances, not only the certified brackets.

These are statements about the discrete scalar observation model, not a bound for the arithmetic Artin correlation.
