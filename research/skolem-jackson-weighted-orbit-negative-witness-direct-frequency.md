# Skolem torus witness: direct Jackson readout replaces simultaneous approximation

[Reading edition #1154](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/SkolemPositivity.md) and [original M34456](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M34456.lean) use torsion removal and a simultaneous torus approximation to turn a negative Laurent value into a negative orbit value. [Stationary-witness analysis](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f77e97a9e38968967cf27f6287ea6e1c45a4babe/sources/skolem-stable-torus-stationary-negative-witness-square-root-precision.md) reduces the margin dependence in their box cutoff from inverse fourth power to inverse second power. [The null-Hessian refinement](https://github.com/eliottcassidy2000/math/blob/b16679d0b2073a9ceff13f3a2fcd95a2d35c9001/research/littlewood-skolem-torus-null-hessian-quadratic-quartic-precision.md) changes the pointwise tolerance in flat directions. Here a different check avoids the orbit approximation problem: average the *original Laurent observable* with a positive trigonometric weight. This yields frequency cutoff O(η^(-1/2)) at a negative margin η with all marked data fixed, without needing a Hessian rank assumption.

## Quotient coordinates with algebraic orbit phases

Let L be the saturated integer relation lattice of the torsion-killed phases ν. Lift a basis b_j of the free quotient Z^n/L and put α_j=ν^(b_j). These r phases are algebraic, lie on the unit circle and have no nontrivial multiplicative relation. Write E_i∈Z^r for the image of e_i in the quotient. Then ν_i=α^(E_i), and f(z)=Re Σ_i c_i z^(E_i) on (S¹)^r is exactly the source's first-half real expression in intrinsic coordinates (at a fixed external evaluation point, residue and parity). If f(z*)=−η<0, set M=Σ|c_i|, S=Σ|c_i|·‖E_i‖₂² and E=max_i‖E_i‖∞. If r=0 the expression is constant and detection is immediate.

## Positive weight and exact frequency budget

For N≥2 use the nonnegative unit-integral circle kernel

    J_N(z) = |1+z+⋯+z^(N−1)|⁴ / [N(2N²+1)/3].

Its Fourier coefficients are normalized autocorrelations of a_j=(N−|j|)_+. Write them j_N(m). They lie in [0,1] and vanish beyond |m|=2(N−1). In particular, Σ_j a_j²=N(2N²+1)/3 and half the squared first-shift difference of a is N. The ℓ₂ triangle inequality for m successive shifts therefore gives

    1−j_N(m) ≤ m²(1−j_N(1)) = 3m²/(2N²+1).

Let K(z)=Π_j J_N(z_j/z*_j). Its convolution with f at the mark differs from f(z*) by at most 3S/(2N²+1): for each monomial, the multiplier is the product of its j_N(E_ij), and 1−Π x_j≤Σ(1−x_j) for x_j∈[0,1]. Choose N with 3S/(2N²+1)<η/2. Then the Haar mean of Kf is <−η/2. This proof even allows a chosen negative point that is not stationary; symmetry of the kernel makes the low-frequency error quadratic.

The Laurent polynomial Kf has coordinate frequency cutoff B=2(N−1)+E and coefficient ℓ₁ norm at most M(4N)^r. Put λ=min_{0<‖a‖∞≤B}|1−α^a|>0. For any block of T successive orbit times, each nonconstant mode has average magnitude ≤2/(Tλ) by the finite geometric sum. Thus if T>4M(4N)^r/(ηλ), the block average of Kf is negative. As K≥0, at least one original orbit value of f in the block is negative. This does not attempt to approximate the entire torus point at that time. The coordinate change may increase heights, but if H bounds h(α_j), the source's Liouville argument gives λ≥3^(−d(rBH+1)) in the same number field of degree d. For fixed carrier, coefficient data and heights, the leading exponent in this explicit separation cost has square-root rather than quartic inverse-margin dependence.

The Fourier estimate was replayed for N=2,…,64 and 4,158 nonnegative frequency cases using integer autocorrelations. No Lean rerun or replacement of the later effective threshold is claimed. The bound is on a frozen negative witness; it neither controls how η changes with the external evaluation point nor constructs geometric descent.
