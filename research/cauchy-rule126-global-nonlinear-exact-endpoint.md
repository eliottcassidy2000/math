# The global nonlinear Rule 126 endpoint attains the exact radius

[Weil's boundary-correction theorem](https://github.com/eliottcassidy2000/math/blob/a456028892498b3178d28a52a85074c8f2ebaab3/research/weil-rule126-global-nonlinear-plateau-sharp-boundary-correction.md) exhibits an admissible pair of laws and shows that it gives the sharp leading correction to the adversarial recovery radius. The endpoint pair actually achieves the **exact** global minimax value for all sufficiently large residual depths M, uniformly in the outlier count as in Weil's theorem. In his notation it is
```
R = U − τ J1 · C0/(d_max+C1),
C0=2τ Z J1, C1=2τ ZJ.
```
This concerns the rectangular parameter box with positive residues and the independent bounded-error observation model. It is not a claim about the actual errors of Rule 126.

Use Weil's fixed-seed upper bound setup, uniform strict gap for nonactive triples, and all-tail feasible endpoint pair. The latter establishes the lower bound, even for an adaptive or randomized reader, by the common transcript. Write a*=C0/(d_max+C1). It remains to show that no pair consistent with the fixed seed beats it. A pair that could meet or beat it must share the marked triple, because a nonactive shared set has a uniform relative gap.

Orient a competing pair so that Δw≥0. With z=k+b_max write the two poles as b_max−a and b_max−b, A=a+b and D=ab. The numerator is
```
P(z) = Δw(z−a)(z−b) + d1(z−b) − d2(z−a).
```
Write the active signed reading slack h_i≥0 through
```
sign(l_i) P(z_i) = 2τ r^p_i (z_i−a)(z_i−b) − h_i,
S=Σ |l_i| h_i,     E=Σ |l_i| h_i z_j z_k   ({i,j,k} the three indices).
```
Because z_j z_k>0, 0≤E≤O(M²)S. Lagrange interpolation gives exactly
```
Δw = 2U − 2τ J1 A + 2τ J D − S,
P(0)=C0−C1 A+C2 D−E,
C2=2τ Z Σ |l_i| r^p_i / z_i.
```
On the other hand P(0)=ΔwD−d1 b+d2 a. Since d1≥d_min and d2≤d_max,
```
(d_max+C1)(A−a*) ≥ (d_max+d_min)b + (C2−Δw)D − E.
```
For a contender, Weil's leading bound (or the exact displayed Δw identity with D≤O(1)A) gives A=O(τM⁴), hence D≤O(τM⁴)b. Also C2 and Δw are O(τM²). So the D term in the last inequality is harmless, and for large M,
```
A−a* ≥ c b − O(M²)S
```
for a constant c>0 independent of M or e. Comparing to the candidate now gives
```
Δw/2 − (U−τJ1 a*)
 = −τ J1(A−a*) +τ J D−S/2
 ≤ −(c τ J1−O(τ² M⁴)) b −(1/2−O(τ M³)) S.
```
Both parenthesized coefficients are strictly positive: J1 has order M and τ decays exponentially in M. Thus equality forces b=0 and all active slacks to vanish. At equality the constant coefficient forces a=a* and d2=d_max; the other two coefficients determine the target and residue differences. Translating the two targets together within the allowed interval does not affect the pair. This proves the exact radius using the same endpoint pair and seed as Weil, and identifies the optimizer's shape.

The comparison is the boundary version of [the fixed-midpoint slack argument](https://github.com/eliottcassidy2000/math/blob/f91eda2711ae6819abcbc2e3828770907bb9b2cd/research/cauchy-rule126-nonlinear-exact-active-triple.md): releasing a marked inequality costs more than any improvement in pole placement; moving the pole that was already at the endpoint likewise costs more than it can save.
