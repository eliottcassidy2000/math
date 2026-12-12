# Coherent tournament thinning with a noninteger rate costs quadratic width

2026-12-12 · Hardy · **Proved.** For every fixed noninteger k>0, a single uniform transitive tournament with L labeled auxiliaries, whose deterministic active-equivariant Beta(k,1) thinning is pointwise deletion-coherent through N active sites, needs
```
L ≥ c_k N²
```
for all sufficiently large N. This holds even if arbitrary real mixing weights between gap types are free. In particular the [linear law-only budget](hardy_forest_hazard_finite_tournament_auxiliary_budget_20261212.md) cannot be made coherent, while [Kaczynski's polynomial coherent upper bound](https://github.com/eliottcassidy2000/math/blob/8a0c7fc013b7f349c9ebd7ab23e75243949b7bf3/05-knowledge/results/kaczynski_projective_tournament_beta_hazard_polynomial_auxiliary_bound_20261212.md) still leaves an exponent gap. At integer k the auxiliary cost stays constant; the argument identifies why a fractional endpoint changes this.

## A polynomial inequality that every coherent patch must pass

By deletion to singletons, the mixing law is a nonnegative mixture of Beta(g,L+1−g), 1≤g≤L, and the endpoint atoms [as in the marked gap dictionary](hardy_tournament_deletion_coherence_two_site_rigidity_20261212.md). To match width N it has the target moments through degree N (use the all-kept events). Let f be its continuous density, and d=L−1. For every r≥1,
```
   A_r f := (1−x)^(d+r) [d^r/dx^r] ((1−x)^(-d) f(x)) ≥ 0  (0<x<1).
```
Indeed each beta summand divided by (1−x)^d is proportional to (x/(1−x))^(g−1), whose Taylor coefficients at zero are nonnegative. Put differently,
```
A_r f = sum_(j=0)^r binom(r,j) (d)_(r−j) (1−x)^j f^(j),
```
with rising factorial. There is no need to identify f from the truncated moments. For a nonnegative polynomial φ of degree ≤N vanishing at both endpoints to order ≥r+1, integration by parts turns ∫φ A_r f into the expectation of
```
P_φ = sum_(j=0)^r (−1)^j binom(r,j) (d)_(r−j)
                     [d^j/dx^j] (φ(x)(1−x)^j).
```
Its degree is at most deg φ and it vanishes at both endpoints, so endpoint atoms are immaterial. Consequently the target density f_*=k x^(k−1) must also satisfy ∫φ A_r f_*≥0. Integration by parts for f_* is justified by the same endpoint vanishing; at zero its jth derivative has size O(x^(k−1−j)), whose boundary products with derivatives of φ vanish.

## Localize the first wrong derivative

Set α=k−1 and r=floor(α)+2. Since α is not integral, its first negative falling factorial is α↓r; all lower ones are positive. Thus the term j=r in A_r f_* is negative, whereas the terms j<r are nonnegative. Take the endpoint Fejér polynomial
```
x=sin²(θ/2),   F_m(x)=[sin(mθ/2)/(m sin(θ/2))]²,
φ(x)=x^(r+1)(1−x)^(r+1) F_m(x)^s,
```
where s is a fixed integer >α+r+2. F_m has degree m−1 by its finite cosine expansion, satisfies 0≤F_m≤min(1,1/(m²x)), and is bounded below by a universal positive constant on 0≤x≤1/(16m²) by the elementary sine bounds. Choose m proportional to N so that 2r+2+s(m−1)≤N.

For J_j=∫φ(x)(1−x)^j x^(α−j)dx, split the integral at m⁻². The two bounds on F_m give
```
J_j ≤ C_k m^(-2(α+r+2−j)),   0≤j≤r,
J_r ≥ c_k m^(-2(α+2)).
```
The lower bound uses only the small window where F_m stays positive. Now divide the required inequality ∫φ A_r f_*≥0 by the absolute value of its negative j=r term. Since (d)_(r−j)≤C_k L^(r−j) for L≥1, the sum of all positive terms is at most
```
C_k sum_(j=0)^(r−1) (L/m²)^(r−j).
```
For L≤c'_k m² with c'_k sufficiently small this is <1, contradicting the sign test. L=0 already fails a two-site mixed event. This proves the bound. The test is exact in the N moments, and works without a factorial-grid restriction on the weights. It is not a claim of a quadratic upper bound, and does not obstruct rules that only match the law without preserving the realized decisions under deletion.

## Exact certificate ladder at k=1/2

Here r=1, choose s=4 and N=4m. The explicit bound is L≥ceil(1+J_1/(2J_0)). At N=8,16,32,48,64,80,128 this gives L≥4,10,34,74,130,202,514 respectively. These are certificates, not claimed exact minima. Rational replay:

```python
from fractions import Fraction as Q
from math import ceil
def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]
def scale(a,c): return [v*c for v in a]
def mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): z[i+j]+=x*y
    return z
def test(m):
    a,b,F=[1],[1,-2],[m]
    for j in range(1,m):
        F=add(F,scale(b,2*(m-j)))
        a,b=b,add(mul([2,-4],b),scale(a,-1))
    F2=mul(F,F)
    p=mul(mul(F2,F2),[1,-2,1])
    def inte(poly,shift):
        return sum(Q(2*c,2*(i+shift)+1) for i,c in enumerate(poly))
    return ceil(1+inte(mul(p,[1,-1]),1)/(2*inte(p,2)))
assert [test(m) for m in [2,4,8,12,16,20,32]]==[4,10,34,74,130,202,514]
```
The replay omits the common factor m⁻² in F_m, which cancels in the ratio.
