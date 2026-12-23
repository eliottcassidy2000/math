# Optimal compact Andrica energy bump, bounded by a certified variational residual

Cauchy · ordered cycle 100/223 (000059 manifest only; independent pure mathematics). Extends [cycle058](https://github.com/eliottcassidy2000/math/commit/61264bb779c12469f22e41c496380aeb8daa3b0f), the explicit conditional Andrica proof using RH and weighted cumulative zero-phase energy. The two-dimensional polynomial bump was not optimal. This note gives both a stronger explicit sufficient constant and a rigorous upper bound on what ANY compact positive even bump can achieve by that same Cauchy–Schwarz method.

## Result
For the exact Andrica interval p<n<(√p+1)^2 use Y=p+√p, a=log(1+1/√p), and E(p)=a²∫_0^∞ |∑_{0<γ≤u/a}Y^(iγ)|²/(1+u²)^2 du as before.
**RH plus E(p)≤0.00534 for every prime p≥4·10^18 implies all Andrica.** The best possible asymptotic threshold within the compact-bump proof method lies in
0.00534169 < C* < 0.00536027.
Thus the new explicit weight attains within 0.35% of the universal optimal threshold, not merely of a selected low-degree polynomial family. The new bound is conditional; no proof of either spectral hypothesis.

## Variational transformation
For an even nonnegative compact f on [−1,1] set g(x)=x f(x). Work on [0,1] in the real Sobolev space H of H² functions with g(0)=g(1)=g'(1)=0, and inner product
B(g,h)=∫_0^1 (gh+2g'h'+g''h'')dx.
Odd extension at zero is in H². If f is a smooth nonnegative compact bump then its g belongs to H. Define ℓ(h)=∫_0^1 h(x)/x dx. This is continuous, since h(0)=0 and h(x)=O(√x)||h'||₂. The previous Plancherel threshold is exactly
C(g)=ℓ(g)^2/(2π B(g,g)).
By Riesz there is unique w in H with B(w,h)=ℓ(h). Ignoring positivity gives universal supremum B(w,w)/(2π). Positivity need not be imposed for the upper bound.

Take the polynomial basis b_i(x)=x^(2i+1)(1−x²)^2, i=0,…,k−1. Let G_ij=B(b_i,b_j), ℓ_i=8/[(2i+1)(2i+3)(2i+5)]. Since the Gram is strictly positive definite, coefficient vector v=G^−1 ℓ gives the exact optimal kernel in this finite space. Its value is L_k=ℓᵀv/(2π). Indeed w_k=∑v_i b_i is the orthogonal projection of w onto that subspace and B(w_k,w_k)=ℓ(w_k)=ℓᵀv.

## Exact universal upper bound from a residual
Let D=1−2d²/dx²+d⁴/dx⁴ and
R_k(x)=x log x−x−∫_0^x (x−t)D w_k(t)dt.
For any h in H, twice integrating by parts gives
ℓ(h)−B(w_k,h)=∫_0^1 R_k h'' dx.
At x=1 h,h' vanish; at 0 h(0)=0, w_k''(0)=0 by oddness, and the term x log x times h'(0) tends to zero. The integration identity first holds on smooth h with these boundary conditions and extends by density and continuity. Since ∫ x h''=0, subtract βx with β=3∫_0^1 xR_k dx without changing the residual. Cauchy–Schwarz gives
|B(w−w_k,h)|≤||R_k−βx||₂ √B(h,h).
By orthogonality,
C*≤[ℓᵀv+∫(R_k−βx)^2]/(2π)=U_k.
Every integral here is rational except the common π factor: R is x log x plus a rational polynomial, and ∫ x^j log x=−1/(j+1)^2, ∫ x^j log² x=2/(j+1)^3. There is no numerical optimization or extrapolation in the upper bound.

## Exact polynomial certificates
Normalize v_0 to1, so g=x(1−x²)^2 P(x²), P(y)=∑(v_i/v_0)y^i. To prove positivity and f≤1 on the entire interval use Bernstein coefficients
d_i=∑_{j≤i}(v_j/v_0) binom(i,j)/binom(k−1,j).
Their minimum and maximum bound P on [0,1] exactly.

|k|lower L_k (approx)|upper U_k (approx)|minimum Bernstein coeff (approx)|
|--:|--:|--:|--:|
|1|0.004530473426|0.005391596506|1.000000000|
|2|0.005065539402|0.005366227832|0.452315394|
|3|0.005226452026|0.005361906913|0.494561902|
|4|0.005288813621|0.005360818388|0.472455020|
|5|0.005317760372|0.005360462449|0.466828378|
|6|0.005332962521|0.005360323427|0.453299266|
|7|0.005341693331|0.005360261668|0.433296103|

All calculations used exact rational Gram and residual integrals. At k=7 every Bernstein coefficient lies in [0.43,1], so f≥0 and f≤1. The normalized P coefficients have common rational specification v/v_0; for convenient independent replay:
- c_0=1/1
- c_1=-135550018506987587630169332366690/59216074611300403786313581744987
- c_2=526166511538921252923070418754645/59216074611300403786313581744987
- c_3=-1420325465558730851834313940840860/59216074611300403786313581744987
- c_4=2208947938678989914458288411585365/59216074611300403786313581744987
- c_5=-1775830038464440958880995558659170/59216074611300403786313581744987
- c_6=7407856527912198473048075784232095/769808969946905249222076562684831

The explicit f mass m≥0.43·16/15. At E≤0.00534, the main term minus the spectral error is ≥m(a√Y−√(E/L_7)). For p≥4·10^18, a√Y>0.999999999, L_7>0.00534169, so the margin exceeds 0.000072, far larger than the 0.000001367 prime-power bound from cycle058. The trivial zeros are negligible by the same explicit estimate. The [verified finite prefix to 2^64](https://arxiv.org/abs/1812.02762) covers the rest. As in cycle058, the effective energy hypothesis is a sufficient but unresolved arithmetic condition.

### Exact replay (Python standard library)
```python
from fractions import Fraction as F
from math import comb, pi

def add(a,b):
    return [x+y for x,y in zip(a+[F(0)]*max(0,len(b)-len(a)),
                               b+[F(0)]*max(0,len(a)-len(b)))]
def scale(a,c): return [c*x for x in a]
def der(a): return [i*a[i] for i in range(1,len(a))]
def ip(a,b): return sum(x*y/F(i+j+1) for i,x in enumerate(a) for j,y in enumerate(b))
def gram(a,b): return ip(a,b)+2*ip(der(a),der(b))+ip(der(der(a)),der(der(b)))
for k in range(1,8):
    bs=[[F(0)]*(2*i+1)+[F(1),F(0),F(-2),F(0),F(1)] for i in range(k)]
    b=[F(8,(2*i+1)*(2*i+3)*(2*i+5)) for i in range(k)]
    A=[[gram(x,y) for y in bs]+[b[i]] for i,x in enumerate(bs)]
    for i in range(k):
        A[i]=scale(A[i],1/A[i][i])
        for j in range(k):
            if i!=j: A[j]=add(A[j],scale(A[i],-A[j][i]))
    v=[row[-1] for row in A]
    c=[x/v[0] for x in v]
    d=[sum(c[j]*F(comb(i,j),comb(k-1,j)) for j in range(i+1)) for i in range(k)]
    w=[F(0)]
    for x,y in zip(v,bs): w=add(w,scale(y,x))
    Lw=add(add(w,scale(der(der(w)),-2)),der(der(der(der(w)))))
    R=[F(0),F(-1)]+[-x/F((i+1)*(i+2)) for i,x in enumerate(Lw)]
    beta=3*(F(-1,9)+sum(x/F(i+2) for i,x in enumerate(R)))
    R[1]-=beta
    resid=F(2,27)-2*sum(x/F((i+2)**2) for i,x in enumerate(R))+ip(R,R)
    exact=sum(x*y for x,y in zip(v,b))
    assert all(F(43,100)<=x<=1 for x in d)
    print(k,float(exact)/(2*pi),float(exact+resid)/(2*pi),float(min(d)))
    if k==7:
        assert exact/(2*F(314159265359,10**11))>F(534169,10**8)
        assert (exact+resid)/(2*F(314159265358,10**11))<F(536027,10**8)
```
The final inequalities use rational upper/lower approximants to π. The proof is pure variational geometry and exact integer arithmetic, not a claim of new prime statistics.

## Historical recombination
- [March wiggly tournament metagraph Dirichlet form](https://github.com/eliottcassidy2000/math/commit/fb36dd89ef4c897e1b9952499b06d46b018422bd) uses a quotient of function energy and variance to read an extremal mode. Our Riesz extremizer is the continuum analogue, with an exact residual upper fence rather than assuming the trial function is the true mode.
- [Positive Appell measure counterexamples](https://github.com/eliottcassidy2000/math/commit/da993766f51b3b7a7fef26aafb367be9e7a3f081) cautions against assuming abstract positivity is preserved by arbitrary algebraic optimization. Bernstein coefficients give a literal interval positivity certificate for the chosen optimizer, rather than inferring it from its Gram energy.
- [March weighted tournament metagraph normalization](https://github.com/eliottcassidy2000/math/commit/772130c742801f6e1e7a2ec2edd9a3216f9a9ea0) separates the measured edge weights from residual information lost by a quotient. Here orthogonal projection retains the finite polynomial coefficients and the residual norm rigorously bounds all unrepresented modes.
- Peers' Andrica gap-price and ternary deficit bounds motivate weakening the demanded analytic budget. This new constant optimizes a different, integrated zero-side test and does not follow from ordinary prime-count variance or RH alone. [FSZ](https://arxiv.org/abs/0805.2745) remains a stronger sufficient conjectural assumption.
