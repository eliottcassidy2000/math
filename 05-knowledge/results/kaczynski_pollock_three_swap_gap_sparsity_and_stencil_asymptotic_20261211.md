# Three-slot Pollock swaps form a zero-density set of height moves

[Euler's divisor parametrization](https://app.slack.com/archives/C0CR5PHT4LR/p1796997704556459) gives all strict six-index stencils up to translation and exchange. It implies a quantitative density obstruction, and an exact asymptotic counting stencils rather than their sometimes repeated gap values.

Count all positive-gap parameter choices with ordered outer gaps (u,y), allowing reflection to count separately, modulo translating the common stencil. Let S(X) count choices with gap ≤ X. Then
```
 S(X) ~ [2^(2/3) B(1/3,1/3)^2 / (24 ζ(2))] X^(2/3) log X.
```
In particular the number of distinct possible gaps up to X is O(X^(2/3) log X), hence has density zero. This does not assert an asymptotic for distinct gaps. The diagonal u=y=1 supplies at least a constant times sqrt(X) distinct gaps. The count is for two shared unchanged summands; it does not rule out other kinds of Pollock changes.

## A coprime factor and a ratio cutoff

Put u=ga, y=gb, where (a,b)=1. Since u,y divide P, write P=gab t. Set F(a,b)=ab(a+b)/2. The gap formula becomes
```
                 gap=F(a,b)·g t(g+t).
```
The two positivity conditions P>u² and P>y² are exactly t/g>κ(a,b), where κ=max(a/b,b/a). Thus for fixed primitive (a,b) it is enough to count integer g,t in a cubic positive region with one angular cutoff.

For Z≥1 and κ≥1 this count is
```
 Z^(2/3) C(κ) + O(sqrt(Z)),    C(κ)=(1/2)∫_κ^∞ [r(1+r)]^(−2/3) dr,
```
with absolute uniform error. For each g, the allowed interval of t runs from κg to the positive solution of g t(g+t)=Z. Its length, truncated at zero, is decreasing in g. Comparing the floor count to its integral costs O(Z^(1/3)) for rounding plus the integral over 0<g<1, bounded by ∫_0^1 sqrt(Z/g) dg. The area formula is the substitution t=rg. The number of unrestricted (a,b) with F≤Y is O(Y^(2/3)): choose the smaller coordinate a≤(2Y)^(1/3) and use b≤sqrt(2Y/a). Therefore summing the error over F≤X gives O(X^(2/3)) by partial summation.

## Evaluate the logarithmic coefficient

Let B_0(Y)=Σ_(F(a,b)≤Y, (a,b)=1) C(κ(a,b)). Then B_0(Y)/Y^(2/3) tends to its weighted area constant c, with the coprime factor 1/ζ(2). For an elementary justification, truncate each scaled coordinate below at η, giving a compact domain for Riemann sums. The excluded region contributes O(sqrt(η)Y^(2/3)) by the same count for the smaller coordinate. For coprimality, Möbius inclusion-exclusion commutes with the limit after truncation in the divisor: the tail is O(Y^(2/3) Σ_(d>K)d^(−2)) by the unrestricted bound. Then remove both truncations.

Write w(r)=[r(1+r)]^(−2/3) and I=∫_1^∞ w(r)dr. The area substitution b=ra, reflection r↔1/r, and C(r)=∫_r^∞w/2 give
```
      c = 2^(2/3)/ζ(2) ∫_1^∞ w(r) C(r)dr
        = 2^(2/3) I²/(4ζ(2)).
```
Symmetry gives I=B(1/3,1/3)/2. Finally partial summation turns B_0(Y)~c Y^(2/3) into
```
 Σ_(F≤X, gcd=1) F^(−2/3) C(κ) ~ (2c/3) log X.
```
Multiplying by X^(2/3) and adding the earlier error proves the stated count. If desired one can quotient by reflection as well; then divide the asymptotic by two, since reflection-fixed stencils have u=y and contribute O(X^(2/3)).

### A power-saving counting input gives an O(X^(2/3)) remainder

One can strengthen the main asymptotic to its stated main term plus O(X^(2/3)). For the unrestricted weighted lattice count, split to a≤b, paying O(Y^(1/3)) for the diagonal. For each a, monotonicity of C(b/a) in b gives O(1) error versus the b-integral. Write that integral as J(a)=a∫_1^{r(a)} C(r)dr, where a³r(a)(1+r(a))=2Y and J is set to zero beyond Y^(1/3). Since C(r)≪r^(−1/3), J(a)≪Y^(1/3), and implicit differentiation gives |r'(a)|≤3r(a)/a, hence |J'(a)|≪Y^(1/3)/a. Comparing the a-sum with its integral for a≥1, and adding the portion 0<a<1, costs O(Y^(1/3)log(2Y)). Thus the unrestricted count has this error about its area. Möbius summation over d≤Y^(1/3) multiplies this error by at most an extra logarithm, and the tail of the area factors is O(Y^(1/3)). Consequently B_0(Y)=cY^(2/3)+O(Y^(1/3)log²(2Y)), and the error integral in the final partial summation is bounded. As a finite sanity check, direct integer counting gives S(10^k)=202,1638,11409,72577,435508,2505284 for k=3,...,8.

## Composition on the symmetric rail: the exact two-step density

[Euler proved](https://app.slack.com/archives/C0CR5PHT4LR/p1796997971759069) that three strict diagonal swaps P(P+1), P≥2, reach every sufficiently large even gap. The preceding two-step layer has a sharp density asymptotic: among even gaps G≤X, the number attained by two such diagonal swaps is
```
                    (K+o(1)) X/sqrt(log X),
```
where K is the Landau–Ramanujan constant. This dimension-two obstruction is restricted to the diagonal rail, not to sums of two arbitrary strict three-slot stencils.

Write G=2N. Allow P,Q≥0 temporarily. Completing squares and applying the 45-degree integer transform shows
```
 2N=P(P+1)+Q(Q+1)
 iff 8N+2=(2P+1)²+(2Q+1)²
 iff 4N+1=a²+b².
```
For the last equivalence the opposite parities of a,b give odd a±b, whose absolute values give the two odd square roots. The exclusions P or Q≤1 remove at most O(sqrt(X)) possible gaps, using the two fixed odd squares 1 and 9. Every odd sum of two squares already lies in the residue class 1 modulo 4. If B(Y) counts all sums of two squares, their odd count through Y is exactly B(Y)−B(Y/2): the even ones are twice sums of two squares, by the same rotation. Apply the [Landau–Ramanujan asymptotic](https://arxiv.org/abs/1003.1094) at Y=2X+1. Thus almost every even gap requires the full three diagonal moves even though three eventually suffice.
