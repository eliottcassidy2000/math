# Mixed-radix families of nonequally spaced, exactly safe shortest filters

This complements [Euler's intrinsic four-harmonic defect](https://github.com/eliottcassidy2000/math/commit/c1461dcb54bf1706f808001b7e907dafbf70d6df) and [the distinction between short and strip-safe filters](grh_near_harmonic_exact_filter_critical_line_safety_20261210.md). The phase geometry changes when the number of optimal atoms is composite: exact shortest filters can remain globally safe even after breaking uniform spacing. This is Fourier geometry, not a claim that the actual Dirichlet ordinates satisfy these relations.

Let n=m+1 and choose any ordered factorization n=a₁⋯a_r with a_i≥2. Put A₀=1 and A_i=a₁⋯a_i, and h₀=2π/n. For each factor take a positive polynomial P_i of degree a_i−1 with palindromic coefficients near those of (1+Y+⋯+Y^(a_i−1))/a_i, normalized at Y=1. Choose independent steps h_i near A_(i−1)h₀. The centered transform
`F(z)=exp(−z Σ_i (a_i−1)h_i/2) Π_i P_i(exp(h_i z))`
has n positive atoms, all its zeros imaginary, and is the **unique shortest** positive filter for some exact frequency tuple near 1,…,m.

At the reference values the mixed-radix expansion k=Σ_i k_i A_(i−1), 0≤k_i<a_i, gives each k=0,…,n−1 exactly once. Thus the ordered sums of steps remain distinct and in the same lexicographic order under a small perturbation; palindromic coefficients make the centered packet symmetric. Each P_i retains all its roots on the unit circle: its original roots there are simple and self-reciprocity pairs a root ζ with 1/conjugate(ζ), so near any isolated original root there is only its own pair. The product therefore has only imaginary zeros in z. At the reference packet the first m positive Fourier zeros are simple (the geometric sum formula). Each persists as a real simple zero near its original frequency; equivalently its neighboring factor contributes it and no other factor does at the reference point. The constructed packet lies in the local positive quadrature chart for those frequencies, so the [local uniqueness and width theorem](grh_positive_filter_exact_local_deformation_20261210.md) makes it exactly shortest.

The parameters are recoverable from the packet: use its radix ordering to recover each step from the corresponding digit increment; summing masses over all other digits recovers each factor's normalized coefficient vector. With the local moment chart this gives analytic safe families of dimension r+Σ_i floor((a_i−1)/2) in frequency space. Uniform spacing is exactly the additional system h_i=A_(i−1)h₁. Once r≥2, changing a step transversally gives an exact globally safe optimum with nonuniform spacing. This is a constrained phase family, not a contradiction to generic off-line leakage.

## Two explicit safe planes near five harmonics

For n=6, the order 2×3 gives
`F(z)=cosh(Az/2)(c+cosh(Bz))/(1+c).`
Given near-harmonic frequencies satisfying
`ω₄=2ω₁+ω₂,    ω₅=ω₁+2ω₂,`
choose A=π/ω₃, B=2π/(ω₁+ω₂), c=−cos(Bω₁). These parameters are near π/3,2π/3,1/2 and both factors are positive with all zeros imaginary. The third frequency is independent, so the packet need not have equally spaced knots. The exact optimal span is A+2B. If ω₃≠ω₁+ω₂ the two steps do not satisfy the equal-spacing relation B=2A.

The order 3×2 yields a different plane:
`ω₃=3ω₁,   ω₅=5ω₁.`
Use the same form with A=π/ω₁, B=2π/(ω₂+ω₄), c=−cos(Bω₂). The two-atom factor then accounts for the odd labels and the three-atom factor accounts for the even ones. Its optimal span is again A+2B, with uniform spacing only at A=3B.

For comparison, for any n the common complementary-sum condition ω_j+ω_(n−j)=S produces a safe equally spaced family with h=2π/S. Its Fourier polynomial has precisely the conjugate root pairs exp(ihω_j), plus the root −1 at a middle frequency when appropriate, so its real palindromic coefficients are close to those of the uniform packet and stay positive. Conversely equal spacing enforces those complementary sums near the harmonic vector. The two six-atom planes show explicitly why this equal-spacing condition ceases to exhaust the safe packets as soon as a nontrivial radix split is available.
