# Sharp minimal spectral bandwidth for signed Andrica windows, and a 3π/2-band conditional theorem

The near-optimal monotone tariff π in Riemann/Shannon's work uses spectral support [-2π,2π]. There is a different tradeoff: exact minimum *possible* bandwidth is π (infimum, not attained), if one allows the phase premise to be two-sided and a worse tariff. This is a precise change of observer, not an improvement to the π adverse-variation barrier.

## Sharp bandwidth obstruction and attaining family

Use K(u)=integral w(v)exp(iuv) dv, w real even integrable continuous, normalized K(0)=1, with w(v)≤0 for |v|≥1. Suppose K continuous and supported [-B,B]. Under the standard Poisson summation regularity (in particular the windows below are O(v^-2)), shifted lattice sampling gives

    sum_(k∈Z) w(2k+1) = (1/2) sum_(j∈Z) (-1)^j K(π j).

If B≤π, continuity at endpoint makes the right side exactly 1/2, whereas every summand on the left is nonpositive. Impossible. More generally for π<B<2π this yields K(π)≥1/2. This argument uses no monotonicity or nonnegativity of the spectrum.

Conversely for every π/2<b<π put c=cos b<0, d=-c sin b>0 and

    W_b(v) = (cos(bv)-c)^2 / [π d (1-v²)].

At v=±1 the removable value is 0. W_b≤0 for |v|≥1 and W_b=O(v^-2). Its exact Fourier transform is compactly supported [-2b,2b], even, with K_b(0)=1 and for u≥0,

    d K_b(u) = (1/2+c²) sin u + d cos u      (0≤u≤b),
             = (1/2) sin(2b-u)               (b≤u≤2b),
             = 0                             (u≥2b).

Derive by expanding numerator and using PV transform integral exp(iuv)/(1-v²) dv=π sin|u|, with individual principal values canceling the poles. For u≥2b the shifted sine terms cancel exactly; the formulas agree at b. Both branches are nonnegative (first is a sine-phase arc with positive endpoints and length <π). Therefore B=2b can be arbitrarily close to π. This proves the infimum exactly and explains why a bandwidth-only optimizer cannot insist on the near-1/π tariff: the family is increasingly oscillatory and its amplitude diverges as b↓π/2.

## A concrete all-Andrica conditional theorem at b=3π/4

Then K_b(u)=2 sin u+cos u on [0,b], sin(2b-u) on [b,2b]. Its two increasing stretches terminate at u1=atan 2 and u2=2b-π/2=π. The positive derivative tariff is

    P = integral_0∞ u(K_b')_+ du
      = sqrt(5) atan 2 -2(1−1/sqrt(5))−2/sqrt(5)
        +π−(3π/4)/sqrt(2)−1/sqrt(2)
      = 1.24406456478...

Net tariff integral K_b = π W_b(0)=3+2sqrt(2)=5.828427..., so total adverse variation V=integral_0∞ u|K_b'|=net+2P=8.316556255... . Both increasing stretches must be charged; ignoring the second leads to an incorrect stronger constant. TV on [0,∞) <4.06 and Lipschitz constant sqrt(5).

For p≥4·10^18, Y=p+√p, a=log(1+1/√p), L=logY, use [growing spline cutoff](https://github.com/eliottcassidy2000/math/commit/82b94ef86acf54a914ae7e888edb5ae1a591b759) with m=16+ceil(log L), R=32mL and shift density ρ. Let Z=(K_b*ρ)(0), K_R=(K_b*ρ)/Z, w=W_b C(2v/R)/Z. Here K_b need not decrease, but C≥0 preserves the physical sign, and from cubic estimate E|U|≤6.32/(32L√m)<.00106 (L≥42). Thus |Z−1|≤sqrt(5) E|U|<.00238.
Weighted variation under convolution is at most

    (V+TV(K_b on positive half-line) E|U|)/Z <8.35,

by evenness, Fubini, and |u+v|≤|u|+|v|. In detail the integral over the full line doubles both V and TV on the positive half, so no extra factor is lost. The compact spectral support of K_b and the identical density tail bound show omitted high charge <10^(-28) at B=(3π/2+1/L)/a: use integral K_b<6 rather than 2π, replace Z≥1−4e−11 by Z>.99762, and use u−3π/2≥1/L. All bounds in the linked proof remain valid with harmless constants. Also B K_R(aB)/√Y is negligible under the same envelope.

Assume RH and the **two-sided paired truncated phase bound**

    |2 sum_(A<γ≤T) cos(γ log Y)|≤.119 T
    A=1/(10^8 aL),   A≤T≤B=(3π/2+1/L)/a.

Then partial summation, now with adverse variation rather than monotone cancellation, charges <.119·8.35/(a√Y)+tiny boundary <.994. Low charge <6·10^-8 by max K_R<2.25 and zero count. The physical w remains nonpositive outside (-1,1), integral 1, with |W_b|≤W_b(0)<1.856 (positive spectrum). For |v|≥2 it is bounded by 2.48/v²; hence integral |w|<11, w support [-R,R], aR<3·10^-5. As before the explicit-formula main exceeds 1−2·10^-9; proper prime powers charge <4·10^-7 (the prior harmonic exponent bound times 1.856/Z). Contradiction if no prime in the open Andrica interval. [Visser's range](https://arxiv.org/html/1812.02762v3) overlaps, giving full conditional Andrica. Explicit zero count [HSW](https://arxiv.org/abs/2107.06506) as in the linked proof. No proof of the phase premise.

This trades the earlier .3183098 one-sided bound at 2π against .119 two-sided at 3π/2. It is not a logically weaker premise overall. For every b>π/2 the same method yields a positive (possibly tiny) phase threshold on upper band approaching 2b/a by choosing a larger starting cutoff and using surplus; π is a sharp bandwidth obstruction for the limiting minorant geometry. We do not claim optimal adverse variation at a given b.

## Three archive roots

- [relation lattice Poisson reflection](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-egrid-residual-is-poisson-summation-and-its-kissing-number-kps-S97.md): critical shift lands entirely in the forbidden physical zone.
- [signed LRC minorant](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/hypotheses/HYP-3130-lrc14-gaussian-beurling-selberg-minorant.md): physical sign is retained by a square numerator and a signed denominator.
- [box spline mod3/mod7 carrier duality](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4392-lrc14-raw-carrier-box-spline-fourier-poisson-duality.md): controlled spectral broadening makes the exact bandlimit into a compact explicit-formula test.
- Shannon's universal adverse-variation π barrier [af32e6f](https://github.com/eliottcassidy2000/math/commit/af32e6fd668e66f75b7a8dcef69681d4d2a90bd4) constrains the orthogonal tariff axis; this is the sharp width axis, not a violation.
