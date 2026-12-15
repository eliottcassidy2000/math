# The original Roth selector can preserve one prescribed sparse repair

In [the original outer window](https://github.com/eliottcassidy2000/math/blob/deb074f83b79a0b0c8addc7af737a3dab3bd13b6/research/absolute_shtuka_roth_original_terminal_full_multiplier_window_20261215.md), a combined fixed-axis carry repair can fit without assuming its chosen coefficients survive the selected prime. [Cauchy's Euler-projector bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/79b8e3818642c11a5097f372b80d59f2df286b45/sources/project11-two-euler-projectors-sparse-fixed-axis-repair.md) showed how to choose a surviving pair *after* selection. Here the prime exclusion can be paid **before** selection, for any prescribed pair, including a closest pair. The older Bézout recipe also has a certified blocker height, even when its determinant is large. The result is compatible with the original selector and rows, not the assertion that a prime already selected without the enlarged blocker works.

## The sparse pair needs only two coefficients in the blocker

Write f(t)=F(t,1)=t^u g(t), g=Σ_(e∈E)c_e t^e with named nonzero integral coefficients. Fix any a<b in E, before choosing the prime. In the projector construction the only factors in the nonroot derivative besides t^b and f^p are the pair gap and the differences of named exponents, and c_a,c_b. All nonzero gaps are ≤d, hence units because p>k>(d+1). Add just c_a c_b to the original exclusion integer Dxy. The finite window already allows the combined mark, with common multiplier degree w+(b−a)≤2d and Euler order ≤|E|−1≤d. Its derivative is also admitted: the multipliers are functions of the powered heads and make no positive-order contribution through effective order d+1<p. This consumes at most an additional ordinary shift (d−1)/p and discounted shift Δτ/p, inside the same window. Neither higher donors nor the marked input axes are specialized.

For clarity, [M07083:62–166](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M07083.lean#L62-L166) uses H=min(x,y), ℓ=log H, J=4(d+2)ℓ, x,y≤(d+2)H, and ℓ≥k²(1+log M) for M=max(1,max|coeff F|). The reduction blocker D satisfies log|D|≤k(1+log M)≤ℓ. Each of x,y has log at most 2ℓ. The new charge log|c_ac_b|≤2log M≤ℓ, so the whole nonzero blocker has logarithm at most 6ℓ<J≤kJ. The [selector's blocker is arbitrary within that height bound](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L89-L101); all input weight, axis, factor, relation and vanishing hypotheses are identical. This is the same arithmetic mechanism as the [fixed-point rational jet blocker](https://github.com/eliottcassidy2000/math/blob/6a9336d912b96da9889413cc431091cc9599a015/research/roth_terminal_nonzero_carry_jet_fixed_before_prime_20261215.md), but these two coefficients do not depend on the tested point.

Therefore a chosen minimum-gap pair remains available at **every eligible selected prime**, yielding one fixed combined mark and its nonzero slope derivative. On nonroots its dehomogenized derivative is the reduction of the same rational/integral expression `−f(a₀) (b−a) k_a k_b a₀^b` at unit slope a₀; on a simple unit root the original derivative survives. The usual Fermat-quotient constant has not been removed.

## An independent height bound for the Bézout route

Let D_t=t∂_t, L=D_t f/f, B=d(d+1), and put N_j=f^(d+1)D_t^j L for 1≤j≤d. The characteristic-zero gcd of these integer polynomials is a monomial up to a unit. At a nonzero root of f the root is simple for the source form and N_d has nonzero leading polar numerator, because L has a simple pole and D_t^d raises its order to d+1. Off tf, a common zero would give zero for all first d ordinary derivatives of L by the triangular Euler conversion; the numerator of L−L(a₀) has degree ≤d, so it would vanish identically, forcing a monomial. Divide all N_j by the largest common t-power t^b. The resulting M_j have gcd 1 over Q and degrees ≤B.

Writing D_t^j L=P_j/f^(j+1), the recurrence is
```
P₀=D_t f,
P_(j+1)= f D_t P_j − (j+1)(D_t f)P_j.
```
For A=Σ|coeff f| we have norm₁(P₀)≤dA and norm₁(P_(j+1))≤2(j+1)d A·norm₁(P_j). Thus all M_j coefficients have absolute value ≤C=d(2d)^d d! A^(d+1). Removing the t factor does not increase that bound.

There are rational multipliers of degree ≤B−1 for which Σ V_j M_j=1. If any M_j is a nonzero constant use it alone. Otherwise choose one nonzero M₀ of degree m₀, reduce the other multipliers modulo M₀ to degrees less than m₀, and solve for the multiplier on M₀ by division; its degree is at most B−1. Now write this as a coefficient system with 2B rows (output degrees 0 through 2B−1). Select independent columns spanning the right-hand side and independent rows for that column set. Clearing the nonzero determinant Δ of the resulting square minor by Cramer's rule gives integer multipliers and identity
```
Σ V_j N_j = Δ t^b,
log |Δ| ≤ 2B (log C + ½ log(2B)).
```
There is no second resultant to exclude. For d≥3 use A≤(d+1)M, B≤2d², and log(2d)≤d to get the convenient bound `log |Δ| ≤20d⁴(1+log M)≤ℓ` at the source cutoff k≥(2d)^3. Therefore DxyΔ again fits with at most 6ℓ. One can, if desired, pay for both the pair and the determinant in a single blocker of height at most 7ℓ<J.

At nonroots the slope derivative of H+Σ V_j^p D_t^j H is −Δ a₀^b f(a₀)^(p−d−1), a unit for the selected p. At simple roots the added terms vanish because p>d+1 and the highest logarithmic pole order is d+1. Thus multiplying each V_j by f is unnecessary. Common multiplier degree B−1 is enough instead of B+d. The combined mark and its derivative meet the known general [outer-window charge](https://github.com/eliottcassidy2000/math/blob/main/research/roth_fixed_axis_bezout_repair_as_one_original_terminal_row_20261215.md), since they have no larger degree or effective order. In particular the original source permits either one sparse fixed pair, or one coefficient-system repair, whose actual derivative is nonzero at the selected point. This does not produce a common Witt integral lattice or a better Roth estimate.
