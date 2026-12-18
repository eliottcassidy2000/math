# Two Dedekind poles for the mean number of extendible marked charts

Let a(M) count the distinct input residues modulo M that extend to genuine local roots of F(t)=(t³−t−1)(t²+23) at all primes dividing M. The deterministic gate wires then introduce no further choices. [The exact local inventory](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8c590fd203dcc8b314cdd4240604d0e9910b980f/sources/rank-three-obstruction-extendible-chart-inventory.md) includes the precision-one collisions at 2 and 13249 and the ramified prime 23.

**Unconditional:** there are constants C>0 and D with
```
∑_(M≤X) a(M) = C X log X + D X + O(X^(4/5)).
```
Put K=Q[root of t³−t−1], E=Q(√−23). For each of these fields write κ and γ for the residue and constant in the Laurent expansion of its Dedekind zeta at 1. Define
```
H(s) = ∏_p [(1+∑_(j≥1) a(p^j) p^(-js)) / (ζ_(K,p)(s) ζ_(E,p)(s))].
C = κ_K κ_E H(1),
D = (κ_K γ_E + κ_E γ_K − κ_K κ_E) H(1) + κ_K κ_E H'(1).
```
At all but the three exceptional primes, the coefficient of p^(-s) in the local chart factor counts degree-one primes of K and E together: distinguish the permutation action on the three cubic roots from the sign action on the two quadratic roots. These are exactly the linear coefficients of the two ideal-Dirichlet factors. The quotient factor has no linear coefficient. The degrees are bounded and all local a(p^j) are bounded, so H has an absolutely convergent Dirichlet series in Re(s)>1/2; the three special factors converge absolutely already in Re(s)>0. All local factors are positive at s=1 and the full product there is positive.

For an explicit error, use [the fixed-field ideal counting theorem](https://ramare-olivier.github.io/Maths/CountingIdeals-jnt.pdf): the cubic and quadratic ideal summatory functions are κ_K t+O(t^(2/3)) and κ_E t+O(t^(1/2)), respectively. In their product convolution, cut the cubic norm at U=X^(3/5) and the quadratic norm at V=X^(2/5). These ranges cover every pair with product ≤X, after subtracting the double counted rectangle. The aggregate errors on the two sums are O(X^(1/2) U^(1/2)) and O(X^(2/3) V^(1/3)), both O(X^(4/5)). The rectangle error has the same bound. Partial summation gives ∑_(N I≤U)1/(N I)=κ_K log U+γ_K+O(U^(-1/3)), and the E version with V and exponent −1/2. Combining gives the main terms of the product convolution. Finally convolve by the absolutely convergent coefficients h(n) of H, using ∑ |h(n)| n^(-4/5)<∞ for the error and absolute convergence at a slightly smaller exponent to extend the two main terms to infinity. The logarithmic term gives H'(1) with the sign displayed above.

In particular every modulus has at least one extendible chart, and the number of such charts averaged over moduli grows logarithmically. Nevertheless none of the charts can be lifted to an actual rational solution of the original fixed-sign determinant system. This is an exact arithmetic calculation in the frozen model, not a statement about auxiliary sections of an absolute shtuka.
