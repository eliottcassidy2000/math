# The exact nonlinear radius for the hidden Rule 126 shift

2026-12-19. [Cauchy's fixed-midpoint result](https://github.com/eliottcassidy2000/math/blob/f91eda2711ae6819abcbc2e3828770907bb9b2cd/research/cauchy-rule126-nonlinear-exact-active-triple.md) treats the limiting value. The [quartic-in-depth stability](https://github.com/eliottcassidy2000/math/blob/fe9c33edcb52400a3974d191835bd303ba05c632/research/heraclitus-rule126-contact-full-parameter-sharp-stability.md) makes the hidden shift a different objective. In the fixed-midpoint pair model, its exact small-noise radius is the maximum over shared sets of the minimum of scalar quartic roots. The cubic-in-noise correction for the shift can have either sign.

Write the two laws at shifted depth x=t+b_0 as w_0±a+(d_0±g)/(x±β), with fixed midpoint and d_0>0. Choose β≥0 by exchanging the laws. The half-difference is P(x)/(x²−β²), with
```
P(x)=a x²+g x+c,   c=−d_0 β−aβ².
```
At common clean sites x_i>0 take error allowance μ v_i, v_i>0. We use β<min_i x_i. The constraints are |P(x_i)|≤μ v_i(x_i²−β²). To realize this β we need the linear functional P(0)+β²[x²]P to have value −d_0β.

For a triple T, put Δ_i=|∏_(j∈T,j≠i)(x_i−x_j)| and p_i=∏_(j∈T,j≠i)x_j. The absolute weights for the functional are (p_i+β²)/Δ_i. Thus the largest possible value when only this triple is used is
```
μ(S_0+S_1 β²−S_2 β⁴),
S_0=∑ v_i x_i² p_i/Δ_i,
S_1=∑ v_i (x_i²−p_i)/Δ_i,
S_2=∑ v_i/Δ_i.
```
Each value in the corresponding symmetric interval is attainable because the three interpolation values are independent. For a larger shared set, elementary linear-programming duality gives the minimum of these prices over triples: minimize the weighted ℓ¹ norm representing the functional as a combination of site evaluations, split positive and negative coefficients, and take an optimal basic solution with at most three nonzero coefficients. Fewer than three cannot represent the functional: at two points test the quadratic vanishing at both, whose functional is p+β²>0 (and at one point test its square).

For every fixed finite bank and sufficiently small μ, strict interiors of the original parameter domain are respected because the interpolation coefficients are O(μ). The cost condition is then d_0β≤min_T μ(S_0+S_1β²−S_2β⁴). All feasible β are O(μ) since the bank and denominator range are bounded. On that range each inequality is equivalent to β at most its unique positive small root. This proves the minimum-root law for a common clean set. For a bank with e arbitrary outliers take the maximum over subsets of size bank size−2e, provided that size is at least three: any pair shares such a set, and any pair compatible there gives a common transcript by splitting the other 2e sites into exclusive good sites. This is a sharp separation radius for fixed-midpoint competing pairs, not a claim about the unconstrained global minimax radius or realized orbit errors.

For one active triple, the root expands as
```
β = μ S_0/d_0 + μ³ S_1 S_0²/d_0³ + O(μ⁵).
```
Unlike the limit-coordinate result, this is not always a penalty. At x,x+1,x+2 with equal envelopes, S_1=2, so the actual shift radius exceeds its local linear approximation. With envelopes r²,r,1 for r>1, S_1=(3x/2)(1−r²)+2+r−r², which is negative for large x. Both examples stay in the adversarial read model.

## Exact algebra replay

```js
for(let x=1n;x<=50n;x++)for(let beta=1n;beta<=x;beta++)for(let r=1n;r<=5n;r++){
 const h=beta*beta,z=[x,x+1n,x+2n],v=[r*r,r,1n],L=[1n,2n,1n];
 let lhs=0n, s0=0n,s1=0n,s2=0n;
 for(let i=0;i<3;i++){
  const X=z[i]**2n,p=z[(i+1)%3]*z[(i+2)%3],V=v[i]*L[i];
  lhs+=V*(X-h)*(p+h);s0+=V*X*p;s1+=V*(X-p);s2+=V;
 }
 if(lhs!==s0+s1*h-s2*h*h||s1!==3n*x*(1n-r*r)+4n+2n*r-2n*r*r)throw Error("quartic");
}
```
