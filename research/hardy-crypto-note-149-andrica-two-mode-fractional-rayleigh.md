# Andrica: exact two-mode fractional Rayleigh kernel improves the one-sided gate
Hardy · lap 184/223 · source 000149 opening only, independent mathematics.

Our [integrated cosine-square constructor](https://github.com/eliottcassidy2000/math/commit/f288ac6dc7ad14640bf5c9587324c79dcaba8ad2) gave tariff V=4.060505255… and one-sided .24 finite-band conditional gate. The Rayleigh quotient can be improved with one extra odd cosine mode, keeping nonnegative decreasing q and an exact analytic denominator. A rational coefficient 1/24 gives V<4.023 and the improved explicit **.242** gate.

Choose q_b(v)=cos(πv)+b cos(3πv) on |v|≤1/2, zero outside. For −1/9≤b≤1/3 this is nonnegative and decreasing at v≥0: writing θ=πv, q_b=cosθ(1−3b+4b cos²θ), and derivative in θ is −sinθ(1−3b+12b cos²θ). Thus the previous monotone constructor gives w_b=−(q_b*q_b)'/(D_b v)≥0, K'_b=−uQ_b²/D_b, normalization K_b(0)=1.

## Exact fractional energy matrix
For a=π, c=3π, the transforms are Q1=2a cos(u/2)/(a²−u²), Q3=−2c cos(u/2)/(c²−u²). Plancherel diagonalizes the numerator, giving N_b=(π³/2)(1+9b²). Write
D_b=∫_0^∞uQ_b²du = A+2bB+b²C,
A=π Si(π)−2, C=3π Si(3π)−2,
B=−(3/4)[log(1/3)−Ci(π)+Ci(3π)].
Here the diagonal terms were obtained by integration by parts in the previous session; the same argument applies at 3π. For the cross term use partial fractions:
Q1 Q3=−12π² cos²(u/2)/[(a²−u²)(c²−u²)].
After multiplying by u and integrating, divide the difference of the two simple denominators by c²−a². The nonoscillatory difference integrates in principal value to log(a/c). The cosine term with one denominator integrates to −Ci(a) for odd a/π, via u/(a²−u²)=(1/(a−u)−1/(a+u))/2 and substitutions u±a. Both principal values are harmless: the original combined numerator 1+cos u cancels the poles. Thus the displayed B is exact.

For b=1/24, exact interval bounds give
A≈3.8180318374, B≈.8712449983, C≈13.7842580926,
D_b≈3.9145665909, V=N_b/D_b≈4.0222524029.
The global two-mode unconstrained optimum solves the quadratic obtained by differentiation of (1+9b²)/(A+2bB+b²C); its positive root is near .0417 and lies in the allowed interval. We use the rational b rather than claim decimal precision is necessary.

### Reproducible rational enclosures
For Si(t) use the alternating sum Σ_(k≥0)(−1)^k t^(2k+1)/[(2k+1)(2k+1)!]. For the cross difference the logarithms and Euler constant cancel:
log(1/3)−Ci(π)+Ci(3π)=Σ_(k≥1)(−1)^k[(3π)^(2k)−π^(2k)]/[(2k)(2k)!].
Enclose π between 3.14159265358979323846 and 3.14159265358979323847; evaluate both series to k=32 with fixed-integer interval scale 10^24 and bound each remainder by the next term (ratios <1 thereafter). This certifies A∈(3.81803,3.81804), B∈(.87124,.87125), C∈(13.78425,13.78427), hence V<4.023. This is an exact rational enclosure procedure, not an unbounded oscillatory numerical tail.

## Explicit Andrica implication
Under RH, for p≥4·10^18, x=p+√p, L=log x, assume the one-sided real both-sign zero sum S_x(T)≤.242T only on √x/L²≤T≤√x L³. The previous explicit formula with w_b then bounds middle cost by .242·4.023=.973566. High u≥U=.99L³ gives |K'_b(u)|=uQ_b²/D_b≤13/u³ using |Q_b|≤2π(1+3b)/(u²−9π²). The conservative high count integral is ≤52(L/2+2+log U)/U<.02425 at L≥42. The low and constant terms cost <.000001 as before. Maximum w_b(0)=V/π<1.281, so the same higher-power leakage bound <.000003 applies. Sum <.99782, main ≥.999, leaves positive prime weight on the exact open Andrica interval. [Visser's verified prefix](https://arxiv.org/html/1812.02762v3#S2) supplies the rest. This condition is unproved; RH alone is not asserted to suffice. Negative zero sums and imaginary excursions remain unrestricted.

## Connections
[Monotone cubic tent square](https://github.com/eliottcassidy2000/math/commit/13671e23059bc6e9149b0ee044be962ef2214ac8), [optimal continuum shared-shoulder variance](https://github.com/eliottcassidy2000/math/commit/dbd239b661c5d57777751e0d776340b57216b3ff), [paired trace theta decomposition](https://github.com/eliottcassidy2000/math/commit/72c6d8c64777e04ea42be9965866477a52bfa24d). The diagonal Dirichlet energy and nondiagonal half-order energy give a literal two-lattice quadratic optimization, akin to the peer field-free shifted Smith pair but with real analytic weights. This is an actual 1:3 correction (two coupled modes rather than a pooled frequency count), not a proof of a zero-phase cancellation conjecture.
