# The Pell equality is absent for algebraic bin scales; a fourth-order test for tuned bins

The [half-grid Pell criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1b96f12af69b09560bbbab4748b5a1be27e53bcf/research/artin-resonance-grid-half-phase-pell-blank-criterion.md) had an untreated equality P=3+Γ. In the two-bin cosine experiment it **cannot occur when u/h is algebraic** (in particular for all rational layouts). For deliberately tuned real parameters, the next term of the exact bracket comparison is below. That term only compares contacts; it does not by itself decide the integer blank count at a tuned equality.

## Algebraic layouts

At two cosine bins m_j has entries
```
(2j+1)! [(u+rh)^(-2j-2) − (u+(r+1)h)^(-2j-2)],    r=0,1.
```
Set a=u/h. Row j is h^(-2j-2) times a vector of rational functions of a over Q. By the [moment determinant formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9f5665d90ee2ecc1e86f63e8361cdb07195576b0/research/artin-stieltjes-finite-frequency-shift-of-blank-threshold.md), γ is det(m₀,m₂)/det(m₀,m₁), so γh² is a positive rational function of a and in particular is nonzero algebraic for algebraic a. The equality would give 2(P−3)π²=γh². Here P is an integer congruent to 1 modulo 8, so P−3≠0. This contradicts transcendence of π. The existing two strict Pell branches therefore exhaust the entire bounded-level boundary window for algebraic layouts; their bounded-side conclusion is still O(1), not necessarily zero.

## Tuned equality and an exact fourth-order secant

Let ε=(h/2πN)², M have rows m₀,m₁, and define a₁=γ(h/2π)², a₂=(m₂ M⁻¹ e₀)(h/2π)⁴, b₂=(m₃ M⁻¹ e₁)(h/2π)⁴. Expanding the exact cosine kernels in the normalized moment basis gives
```
F₀(x)=x+a₂ x³/N⁴+O(N⁻⁶),
F₁(x)=x²−a₁ x³/N²+b₂ x⁴/N⁴+O(N⁻⁶).
```
The remainders hold in fixed C^k norms by the same moment expansion. Hence, with Q=x(1−x),
```
H(x)=Q [1−a₁(1+x)/N²
         + (b₂(1+x+x²)−a₂ x)/N⁴] + O(N⁻⁶).
```
The exact bracket midpoint at fixed Pell level P with J=2⌊√2 N⌋+1 is N²(J²/4+1/4)/(J²/4−1/4)². In particular
```
m = 1/2 +(3−P)/(16N²) +(P−1)(P−5)/(128N⁴) + O(N⁻⁶),
δ² = 1/(8N²)+O(N⁻⁴)
```
where δ is the half-width. The secant is H′(m)+δ²H‴(m)/6+O(N⁻⁶); H‴(m)=6a₁/N²+O(N⁻⁴). The coefficient of N⁻² is (P−3−2a₁)/8, in the orientation upper minus lower. At equality P=3+2a₁ the surviving secant is therefore
```
[(1−7a₁²)/16 + a₁/8 +(2b₂−a₂)/4]/N⁴ + O(N⁻⁶).
```
A nonzero value separates the sites at order N⁻⁵ in H, not N⁻³ as at the strict Pell levels. That is below the O(N⁻⁴) normalized integer rounding budget; the strict-level proof cannot simply be reapplied. The useful split is algebraic exclusion of exact resonance versus geometric contact comparison once a nonalgebraic layout has been tuned to one.