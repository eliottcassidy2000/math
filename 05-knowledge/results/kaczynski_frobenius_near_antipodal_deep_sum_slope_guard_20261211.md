# The near-antipodal slope guard for two equal-exponent Frobenius charts

Euler's slope threshold extends through arbitrarily deep cancellation of the quadratic coefficient when the two principal charts have a common exponent. The preserved quantity is the **deep sum** itself. There are no cubic critical fibers in this model: a degenerate critical point means exact cancellation of the entire shallow read.

Let p be odd, s≥1, and γ,γ−1 units in Z_p. Take unit centers u,v and unit amplitudes A,H. Define the two analytic power charts on their unit disks by
\[
 g(t)=A(1+t/u)^\gamma+H(1-t/v)^\gamma,\quad t\in p^s\mathbb Z_p .
\]
This convention absorbs the value of a chosen tame branch into its amplitude. Let S=u+v, c=v_p(S), and ℓ=v_p(g'(0)), allowing infinity. Then:

- If ℓ<s+c, g is a scaled isometry with offset ℓ: \(v_p(g(t)-g(t'))=\ell+v_p(t-t')\). Modulo shallow depth r this gives a uniform image of size p^max(0,r−s−ℓ).
- If c is finite and ℓ≥s+c, there is a unique critical t_* in the disk. After translating and an analytic isometric change of the input coordinate the read is exactly \(g(t_*)+p^c\eta z^2\) for a unit η, with \(z\in p^s\mathbb Z_p\). Thus the full quadratic histogram applies at active depth max(0,r−2s−c).
- If S=0 and ℓ is infinite, g is constant. If S=0 and ℓ is finite, the first case applies.

At a non-antipodal tame pair c=0, this recovers the old threshold ℓ≥s. When S is very small, the quadratic branch needs agreement of the slopes deeper by exactly c, and the square read itself loses those c output digits. This is a local shared-exponent comparison, not a claim about unrelated orbit families.

## Proof

Set \(C_1=A/u,\ C_2=H/v\), so \(g'(0)=\gamma(C_1-C_2)\). In the coefficient of \(t^n\) for n≥2, separate the \(C_2-C_1\) term. The remaining factor is proportional to \(u^{1-n}+(-1)^n v^{1-n}\), divisible by S because its unit-denominator numerator vanishes at v=−u. Thus all higher coefficients are divisible by p^min(c,ℓ), since the binomial coefficients of a p-adic integer exponent are integral. Factoring t−t' from a higher term costs a further at least s digits. If ℓ<s+c all these contributions are strictly smaller than the first derivative in p-adic norm, proving the isometry. After translation and division by its scale, exact isometry induces a bijection on each finite residue ring, hence a bijection of the compact disk.

For a critical point, compare the two derivative terms by
\[
 F(t)=\frac{1-t/v}{1+t/u}.
\]
If S≠0, this Möbius map is an exact isometry of offset c and maps the input disk bijectively to 1+p^(s+c)Z_p. In fact the numerator of F(t)−F(t') is a unit times S(t−t'), and the inverse follows from the same fractional-linear expression (or from the finite residue bijections). Raising to γ−1 preserves and bijects this multiplicative disk because γ−1 is a p-adic unit. The equation \(F(t)^{\gamma-1}=C_1/C_2\) has a unique solution exactly when ℓ≥s+c.

Recenter at the solution, with unit centers U=u+t_*, V=v−t_*. The corresponding amplitudes divided by U,V coincide by criticality, say with common value C. The coefficient at order n≥2 is now
\[
 C\binom{\gamma}{n}\bigl(U^{1-n}+(-1)^nV^{1-n}\bigr).
\]
Every such coefficient retains S=U+V. At n=2 the valuation is **exactly** c, because binom(γ,2) is a unit and the geometric factor is S/(UV). All later coefficients after stripping p^c are integral, so the analytic unit multiplying the quadratic is 1 modulo p after normalization by its constant coefficient. It has an analytic square root on the disk, and z=(t−t_*) times that square root is an isometric bijection: its derivative at the center is 1 and its higher coefficients are integral. This yields the claimed square law. If S=0, the two normalized power factors coincide; criticality means their amplitudes add to zero (up to a constant term if the original charts included additive constants), leaving a constant read.
