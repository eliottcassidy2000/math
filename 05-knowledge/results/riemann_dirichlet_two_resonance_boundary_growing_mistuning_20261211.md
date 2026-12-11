# Two angular resonance lines survive the growing-denominator boundary

2026-12-11. At the [growing-denominator boundary](https://github.com/eliottcassidy2000/math/commit/283410ab8838c1042b9cf790e917f3f767b1be97), a secondary angular line has the same size as the exact rational resonance. This note proves a uniform two-line formula even under growing mistuning: the exact rational line can disappear while the secondary line persists. Use the [rate-one radial angular support convention](https://github.com/eliottcassidy2000/math/commit/4336c2b262ff31e2fd20f70fad5e6fe6866c0913/05-knowledge/results/riemann_dirichlet_rational_borderline_resonant_detuned_cutoff_20261211.md), with optimized value C(Ω,d).

Let J→∞ through odd integers, B/J³→b>0, A=JB+1, d∼γ A³ with γ>0. Let Δ=BΩ−Ad now be allowed to grow, subject to
     
    1+|Δ| = o(sqrt(d J³)).

Then, with C∞ and κ from the slow profile, and with R_B and P_η defined in the rate-one note,
     
    C(Ω,d)=C∞+κ/d
            + (A^−3/8) max P_(2Δ) R_B
            + [B/(d J³)] Ξ
            + o(A^−3).

The constant Ξ is the maximum of the mean-zero negative antiderivative of R_1; equivalently Ξ=∫_0^s R_1(u)du, where s is its unique zero in (0,π). Numerically s≈1.48862965 and Ξ≈0.12615433. The two extra terms are independently maximized to this precision. In particular |Δ|→∞ kills the first (exact-rational) correction relative to A^−3, but not the second. The permitted mistuning scale is sufficient, not known sharp. This is an angular support estimate; an actual-prime version requires a separate uniform approximation at the displayed scale.

## The two lines and their phases

Use Fourier indices (n,k) in the fast and slow angles. For n≠0 write k=−Jn+r. The radial frequency is
     
    nΩ+kd = (d/B)[n+Br+(Δ/d)n].

The exact rational line is (n,k)=(Bj,−Aj). It has radial divisor 1−ijΔ, and since A+B=(J+1)B+1 is odd its leading block is A^−3 P_(2Δ)R_B(2ψ)/8, ψ=Bα−Aβ. The cone expansion is uniform for these directions (B/A→0), and dominated summation is uniform in Δ since the averaging factors have modulus at most 1.

The nearest-integer secondary line is (n,k)=(j,−Jj). Its phase is χ=α−Jβ and radial speed per harmonic is (d+Δ)/B∼d/B. Because J is odd the cone profile for this line is R_1. Divide its Fourier coefficients by the radial divisor and rescale by d J³/B. The limit is the negative antiderivative of R_1, uniformly in χ, by cubic decay and the additional harmonic factor 1/j. Since R_1 is even and strictly decreasing on (0,π), that antiderivative is odd, and its positive maximum is the integral stated above.

The phase relation is ψ=Bχ−β. Fix β at the slow maximum and ψ at an exact-line maximum. The compatible χ form a mesh of spacing 2π/B, so one lies within π/B of the secondary maximum. The error from approximating that maximum is o(A^−3), while β and ψ were fixed exactly. Thus the coupled phase optimization attains the sum of the three separate maxima asymptotically.

## All other fast modes are smaller

The following estimates are uniform near the equal weights, where the conical Fourier decay is cubic. The low range |k|≤J|n|/2 costs O(1/(dJ)) in total, since |nΩ+kd|≳dJ|n|. In the complementary range, set T=d/[2(1+|Δ|)], which is much larger than B in the stated range.

For |n|≤B/2, after removing r=0 one has |n+Br+(Δ/d)n|≳B|r|. Summing the near band |k|≍J|n| uses a harmonic sum and costs O(log(2J)/(dJ³)) in total. The far band |k|≫J|n| has immediate denominator ≳d|k| and is smaller. For B/2<|n|≤T the nonzero integer n+Br is changed by at most 1/2; removing the exact rational line bounds the radial multiplier by O(B/d). The cubic Fourier tail over |k|>J|n|/2 and these n then costs O(1/(dJ²)).

For |n|>T discard the multiplier for just the nearest integer k to −nΩ/d. Its Fourier tail is O(1/(J³T²)), which is o(1/d) precisely under the displayed sufficient condition on Δ. Every other k in the near band has radial denominator bounded below by d times a constant times its distance from that nearest k, giving the same harmonic-sum bound as before. The farther k again have denominator ≳d|k|. Thus the remainder outside the two lines and j=0 is o(A^−3). The slow j=0 term is V(β)/d+O(d^−2) as usual.

Finally, the change of the two line contributions with respect to weights has Lipschitz bounds O(A^−2) and O(B/(dJ²)), respectively, by quadratic Fourier decay for the weight derivative near the conical zeros. Along with the slow O(d^−1) term, their squared size is o(A^−3). The strict quadratic equal-weight minimum of the full-torus mean, and the uniform o(A^−3) remainder, therefore transfer the expansion through weight minimization just as in the fixed-denominator argument. No replacement by independently randomized phases is used.
