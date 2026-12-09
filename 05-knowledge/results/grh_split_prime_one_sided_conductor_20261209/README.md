# A one-sided split-prime test for GRH, and the necessary conductor budget

2026-12-09. Extends the repository's [RH dilation tests](../rh_dilation_half_prime_pythagorean_20261208/README.md), [prime-only character moments](../grh_positive_tournament_moments_prime_only_polynomial_samples_20261208.md), and [character relay](../dirichlet_grh_tournament_character_relay_20261208/README.md). The [independent verification of the Alpöge–Claude Dirichlet result](https://math.mit.edu/~drew/shortgrh/) covers Dirichlet L-functions, not general Dedekind zeta functions. We give an exact one-sided test and a conductor-size obstruction, not an independent proof of the sign or of general GRH.

## 1. A self-contained sign target using only primes and ordinary squares

For a number field K let d=[K:Q], D=|disc(K)|, and let r_K(p) count prime ideals of residue degree one over the rational prime p. Set
\[
 A_K(X)=d^{-1}\sum_p r_K(p)(X-p)_+\log p,\qquad
 Q(X)=\sum_{n\ge1}(X-n^2)_+.
\]
For λ>1 and β≥0 use
\[
 F_{K,\beta}(X)=\lambda^2 A_K(X)-A_K(\lambda X)+\beta Q(X).
\]
One-sided criterion: RH for ζ_K is equivalent to existence of a finite β such that F_{K,β} is eventually nonnegative. In the forward direction a sufficient β is C_λ(1+log D/d), with an effective C_λ. In a Galois field r_K(p)/d is the indicator of complete splitting apart from the finitely many ramified primes, which may be omitted without changing the result. For K=Q(ζ_q) the stream is just primes p≡1 mod q, and ζ_K factors into the primitive functions attached to all χ mod q. Hence it tests every such character and every conductor dividing q, without choosing a different prime-side observable per character.

For the necessity of RH from a passing sign, use the Mellin transform with measure X^{-s-2}dX. After finite-interval entire corrections its transform is
\[
 \frac{\lambda^2-\lambda^{s+1}}{d\,s(s+1)}
       \left(-\frac{\zeta_K'}{\zeta_K}(s)\right)
 +\frac{\beta\zeta(2s)}{s(s+1)}
 +\text{a holomorphic term in Re(s)>1/2}.
\]
The omitted prime powers and higher residue degrees are absolutely convergent in that half-plane: over each p their degree weights, divided by d, have sum at most one before summing powers. The main pole at 1 is canceled. At a real zero σ in (1/2,1) the pole's residue is **negative**; at a nonreal zero in the half-plane the factor does not vanish and all coincident zeros add multiplicities. This is why the orientation of the dilation matters.

If F is eventually nonnegative, Landau's positivity theorem for the Mellin/Laplace transform forces a real singularity at its abscissa of convergence if finite. To see the principle, expand at a real point to the right of the abscissa: the moments of the nonnegative tail then give the Taylor series towards the left with nonnegative coefficients, so analyticity across the boundary would extend convergence by monotone convergence. An off-line pole implies the abscissa is at least its real part and therefore above 1/2. But a real point there is either regular or a negative-residue pole, which cannot be approached from the right by the transform of a nonnegative tail. This rules out such zeros including real exceptional zeros. The functional equation excludes their reflected counterparts.

Conversely, on RH apply the integrated prime-ideal explicit formula (Perron kernel 1/[s(s+1)]). The pole at 1 gives X²/(2d); the nontrivial zeros give
\[
  -d^{-1}\sum_\rho X^{1+\rho}/[\rho(\rho+1)] ,
\]
absolutely convergent after the smoothing. The residue at zero and the lower contour give O_K(X log(2X)), sufficient here; this follows by shifting to a fixed line left of zero and using the functional equation and horizontal contours avoiding the zeros. The omissions cost O(X^{3/2}) with absolute constant after division by d, by Chebyshev summation over rational p with f k≥2. By [Dedekind zero-counting](https://arxiv.org/abs/2102.04663), the absolute normalized zero sum is O_λ(1+log D/d). Finally Q(X)=(2/3)X^{3/2}+O(X), by the formula for sums of squares, so large enough β works.

There is also an exact sparse sampling rule: it suffices to test at the unscaled prime knots and the ordinary square knots. Between successive such knots all remaining slope jumps, at p/λ, are downward, so F is concave there and is above the line joining endpoints. The rule is valid without any analytic hypothesis and includes coincident knots.

## 2. A log conductor payment is necessary, not just an artefact of a triangle bound

On RH write
\[
 \mathcal K_\lambda(t)=\frac{\lambda^2-\lambda^{3/2+it}}{(1/2+it)(3/2+it)},
 \qquad H_K(u)=d^{-1}\sum_{\rho}\mathcal K_\lambda(\Im\rho)e^{iu\Im\rho}.
\]
Then F(e^u)e^{-3u/2}=(2/3)β−H_K(u)+O_λ(1)+o_K(1); the bounded O_λ(1) is the normalized omitted-prime-power term with its sign. The H series is real and absolutely and uniformly convergent for each K. In the cyclotomic case the omitted term has a limit: it is negative and of size (λ²−λ^{3/2})(2/3)·#{a mod q:a²=1}/φ(q), by the PNT for AP and the integrated square row. Higher exponents are o(1). The bounded form is enough for the following argument in all fields.

Set ℓ_K=(log D)/d. Along RH fields with ℓ_K→∞,
\[
 \frac1{\log D}\sum_\rho \delta_{\Im\rho}\ \longrightarrow\ \frac{dt}{2\pi}
\]
vaguely. For a Schwartz function with compact Fourier support, the discriminant term of [the Weil explicit formula](https://www.math.u-bordeaux.fr/~kbelabas/research/residue-arxiv.pdf) gives the stated density. The terms at the poles are O_f(1), gamma factors O_f(d), and only a fixed finite range of rational primes can appear, with total O_f(d). Divide by log D. Approximation by Fourier cutoffs in Schwartz seminorms and the local zero count O(log D+d log(2+|T|)) per unit interval give vague convergence and also convergence against the continuous O((1+|t|)^(-2)) kernels used here. The latter extension follows by a uniform tail bound O((1+log T)/T) and compact approximation. This argument uses signed ordinates on RH; it is not a zero-density claim away from the line.

Consequently H_K(u)/ℓ_K tends at each fixed u to the transform of K_λ. Write h(u)=e^(-u/2)(1−e^(-u)) for u≥0 and zero otherwise. Fourier inversion gives
\[
 k_\lambda(u)=\lambda^2 h(u)-\lambda^{3/2}h(u+\log\lambda).
\]
For u≥0 this is e^(-u/2)[λ²−λ−(λ²−1)e^(-u)]. It attains its positive maximum at u_*=log[3(λ+1)/λ], with
\[
 k_\lambda(u_*)=\frac23(\lambda^2-\lambda)
       \sqrt{\frac{\lambda}{3(\lambda+1)}}.
\]
A fixed-u value really is relevant to eventual positivity. At each fixed K the absolutely convergent exponential sum H_K is uniformly almost periodic: approximate by a finite sum, find arbitrarily large simultaneous returns to the origin of its phase torus, and bound the omitted tail uniformly. Thus the value at u_* recurs arbitrarily late to arbitrary accuracy. This step uses no linear-independence conjecture. Eventual positivity therefore requires
\[
 \liminf_{\ell_K\to\infty}\frac{\beta}{\ell_K}
 \ \ge\ (\lambda^2-\lambda)\sqrt{\frac{\lambda}{3(\lambda+1)}}.
\]
The zero-counting upper bound gives a matching order in ℓ_K. More sharply the asymptotic upper slope is at most 3/(4π) times ∫|K_λ(t)|dt, by the same weak convergence and uniform tail check. For prime cyclotomic conductor q, d=q−1 and log D=(q−2)log q; thus at doubling the lower coefficient is (2√2/3)log q in front of Q(X). A bounded bias, or one o(log q), fails in sufficiently large conductors even on the correct zero line.

Optional sharp version: if distinct positive ordinates for a fixed cyclotomic field are linearly independent over Q, Kronecker approximation gives sup H_K=H_K's central constant plus the sum of absolute amplitudes of all noncentral terms. Coefficients of coincident ordinates have the same phases because they only differ by multiplicity. The central term is o(ℓ_K) in root-discriminant limits by vague convergence to a measure with no atom at zero. Under that independence condition in such a family the upper slope is therefore sharp. No such hypothesis was used for the log-scale lower bound.

## 3. What the marked information must do

The residue-1 projector is useful because it assigns equal positive multiplicity to overlapping zero signals, not because it separates individual characters. Reversing the dilation can let a positive real pole help the sign. Discarding the phase of K_λ makes the upper triangle bound simple but cannot explain the conductor-size positive lobe and thus cannot explain eventual failures. A raw bounded-bias positivity argument is now ruled out in this class even with the theorem assumed true. A genuine independent route would need the prime-side lower bound with a correctly scaled bias, or a different kernel that evades this nonzero transform lobe. The arithmetic knot criterion makes that missing lower bound a precise finite-at-each-height test; it does not establish it.

The replay verifies the Fourier conventions numerically for four dilations and checks the exact square-ramp formula. The proofs and the conductor constants do not rely on quadrature.
