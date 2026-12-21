# Guarded Collatz survival has a phase and an exact dyadic subtraction

This extends the [zero-intercept height guard](https://github.com/eliottcassidy2000/math/commit/2a269f1a6538acb7e5bd3afa8ae3d7cdc0596aa5) and [ordinary first-drop phase](https://github.com/eliottcassidy2000/math/commit/b9d2441700454715e52528b4229748eba2a33980). Use shortcut Collatz, dividing by two on each step. In the universal test with guard n>λK, start at y=n+K and ask whether some positive-time iterate is <n by depth t. Call a residue class certified if this is true for every positive integer start in the class and each admissible n,K≥0 (with n>0). Including K=0 ensures the test is not vacuous on the smallest starts. The hardest threshold for each y is n=floor(γy)+1 with γ=λ/(1+λ). Here λ is fixed positive algebraic.

Put h=−log₃γ, α=log₃2, θ=ln(α/(1−α)), σ²=α(1−α), and ρ=exp(−D(α||1/2)). Under fair bits set S_j=#odds−αj and M_k=max(0,−S_1,…,−S_k). Write μ_k(dm)=ρ⁻ᵏ Pr(M_k∈dm), μ₀=δ₀, and B(x)=exp[−θ(ceil(x)−x)]. The fraction P_t of nonpassing depth-t residue classes for the **universal** n>λK test satisfies
  P_t = ρᵗ t⁻³ᐟ² [G_h({αt})+O_λ(t⁻¹ᐟ²)].
  Here G_h=F_h except when γ=2⁻ᵐ for an integer m≥1. In that case
  **G_h(x)=F_h(x)−(2ρ)⁻ᵐ F₀(x−mα)**.
  For all real h≥0 the coefficient barrier itself has phase
  F_h(x) = [((1−e⁻θ)√(2πσ²))⁻¹] Σₖ≥₀ ∫_[0,h] e^{θ(h−u)} B(x−kα−h+u) μ_k(du).

## Why the exception is real
 For positive integer y the smallest admissible comparison target is n=floor(γy)+1: take K=y−n; larger n only makes descent easier. Along a fixed word write Tʲ(y)=A_j y+B_j. If A_j=γ and at least one odd step occurred, B_j>0, so integer Tʲ(y)>γy implies Tʲ(y)≥n. If the prefix is all even, A_j=γ=2⁻ʲ and B_j=0, so every y on that prefix actually **descends below n**, despite equality of multipliers. Inside coefficient survivors the affected words are exactly Eᵐ followed by an unshifted coefficient survivor, mass 2⁻ᵐs_(t−m). At λ=1, for example, all even y pass at the first step. This is not a lower-order correction.

## Integer transfer away from that exception
 If a word first reaches A_j<γ, the affine correction there is ≤t/3 by summing the earlier charges (earlier multipliers ≥γ). A fixed-algebraic-logs estimate ([Matveev](https://m.mathnet.ru/eng/im314)) gives γ−A_j≥c_λ t⁻ᴷλ at a strict crossing: use the nonzero j ln2−s ln3+lnγ, which lies in (0,ln2]. Thus all y above a polynomial threshold pass via this prefix. At most polynomially many depth-t residues have a smaller positive representative. Conversely, if all A_j≥γ and the all-even equality exception is absent, a sufficiently large representative fails the minimal target test: strict slopes give a gap >1, and equality with B_j>0 was settled above. This sandwiches P_t against the corrected coefficient fraction with error O_λ(poly(t)2⁻ᵗ). The assumption of algebraic λ is for this integer transfer; the coefficient formula works for every fixed real h≥0.

## Sharp phase mechanism
 Every F_h has downward jumps at x={h+rα}, r≥0. A mark u>0 in μ_k comes from a maximum attained at j≤k, so u=jα−s and its jump is at h+(k−j)α mod 1. The atom u=0 in μ_r alone gives jump at least e^{θh}A_r/√(2πσ²), A_r=ρ⁻ʳ Pr(M_r=0). In the exceptional case the subtraction removes only (2ρ)⁻ᵐA_r/√(2πσ²) there. Hence all these jumps remain downward and nonzero. The sum has finite total variation and the sampled phase cannot converge to a constant. I do not claim every harmonic survives for h>0.

### Proof and checks

- Apply [Spitzer’s positive-part maximum identity](https://doi.org/10.1090/S0002-9947-1956-0079851-X) to −S. In the algebra of measures on [0,h] with convolution and truncation, Σ μ_k zᵏ=exp_*(Σ β_j zʲ), where β_j=ρ⁻ʲ/j times the distribution of (−S_j)^+, restricted to [0,h]. Laplace transforms give the identity coefficientwise; mass above h can never reenter because the summands are nonnegative.
- The Bernoulli(α) tilt and Stirling give, uniformly in 0≤L≤h,
  t³ᐟ² β_t([0,L]) = e^{θL} B(αt−L)/[(1−e⁻θ)√(2πσ²)] + O_h(t⁻¹).
  Indeed this is the endpoint condition S_t≥−L with the ordinary ceiling and geometric tail. In particular the truncated total mass is O_h(t⁻³ᐟ²). Expand the convolution exponential and separate the unique summand >t/2. The other parts have total time k, and integrating their total maximum mark u leaves slack L=h−u for the large part. This yields the displayed F_h. Quantitatively the m-fold time-tail mass is O_h(m³ᐟ² M^(m−1)/√x), M=Σ β_t([0,h]), by the union bound on one part ≥x/m. Replacing t/(t−k) by 1 and extending the k sum costs O_h(t⁻¹ᐟ²) after normalization. In the leftover case two parts are ≥t/r and ≥t/[2(r−1)] in an r-fold convolution, so its normalized size is O_h(t⁻¹ᐟ²) times a polynomial in r and powers of M, summable with 1/r!. This is the same coefficient argument as the unshifted proof, with marks carried through the convolution. Uniform summability justifies the jump claims.
- Independent integer check: track maxima as αj−s via exact comparisons of 2^j/3^s. The full measure coefficient recurrence n·counts(M_n)=Σ_{i=1}^n counts((−S_i)^+)*counts(M_(n−i)) matched through depth 25 (218 distinct maximum marks at 25). Depth 13 over all 8,192 large representatives (y=10¹⁰·2¹³+r) gave [coefficient survivors, all-even exclusions, actual nonpassers]: γ=1/2 [1205,226,979]; γ=1/4 [2354,128,2226]; γ=9/16 [866,0,866]; γ=2/3 [734,0,734]; γ=3/4 [674,0,674]. In particular equality with positive additive correction at 9/16 does not behave like the all-even case.

This is a count of certified residue classes for a particular universal guard. It does not force each integer orbit to leave the surviving classes. The half-depth and irrational-time phase statements do not use an assumption about eventual convergence.
