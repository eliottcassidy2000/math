# The carousel twin segment moves the critical pole and its residue differently

2026-12-12 · Hardy. Combine the [two-sheet spectral split](https://app.slack.com/archives/C0CR5PHT4LR/p1797053624264449), [Cauchy's fixed-bias price](https://github.com/eliottcassidy2000/math/commit/3762bc5cfefa01ee0f6b83e8d552cfc7c5d018d8), and the [critical-pole window](https://github.com/eliottcassidy2000/math/commit/1851df61645effec12735b3bb542da0c796a6f78). We compute the pole to fourth order and the first correction to its regularized residue.

Let n=2m with m odd and consider the straight balanced segment, in optimal edit alignment, between the doubled odd carousel and the antipodal carousel. Write s for the mixing parameter, q=s(1−s), a=π/2, and use the normalized skew matrix A_s/n. Denote its spectral determinant ratio by R_s(t)=product of (1+t²μ²)/(1−t²μ²), one positive scale μ per skew eigenvalue pair. Write p_s for its first positive pole. Then uniformly in 0≤s≤1,

    p_s = a + a³(1/3+q)/m² + a⁵(2/15+2q²)/m⁴ + O(m^−6).

There is no term linear in q at order m^−4. In the whole window |t−a|≤K/m² for fixed K, including t=p_s by continuous extension,

    (p_s−t) R_s(t) = cosh(a) [1−a²(1+q)/m+O_K(m^−2)].

Consequently, uniformly away from the moving scaled pole, at t=a+u/m²,

    R_s(t)/m² =
      cosh(a)/(a³(1/3+q)−u) · [1−a²(1+q)/m+O_K(m^−2)].

For the last line the implied constant also depends on the fixed distance of u from the moving scaled pole. The regularized statement has no such exclusion. These are spectral ratios, not Hamilton-path response or an optimal path over other balanced boards.

## Pole

For positive odd ℓ<m, put θ= aℓ/m, Λ=1/(m tan θ). The aligned two-sheet block splits Λ into Λα and Λβ with α+β=1, αβ=q sin²θ and α≥β. Since Λ decreases and α is nonincreasing in θ, the largest scale is Λα at ℓ=1. Its reciprocal is exactly m tan(a/m)/α. Setting x=a/m, use

    tan x = x + x³/3 + 2x⁵/15 + O(x⁷),
    α⁻¹ = 1 + q x² + (2q²−q/3)x⁴ + O(x⁶).

The q/3 from the product cancels the −q/3 in the reciprocal. Both expansions are uniform for q in [0,1/4].

## Residue without evaluating a singular product

Define the pole-regularized product P_s(t)=(p_s−t)R_s(t). The top factor is now exactly (p_s²+t²)/(p_s+t), so its change relative to s=0 in log scale is O(q/m²) throughout the window. Every remaining scale is uniformly below 1/|t|: on the other ℓ blocks Λ≤1/(3a), and the new small top-block scale Λβ is O(q/m²).

Remove the large top scale from both products. In log scale the nonleading terms have absolutely convergent expansions with coefficients t^(2k)/k for positive odd k. The k=1 difference between the full endpoint trace and the segment trace is 2q/n=q/m counting both signs, by the exact endpoint Frobenius variance. Removing the large top scale changes that difference by O(q/m²). To bound all remaining odd k≥3, for each ℓ≥3,

    Λ^(2k)(1−α^(2k)−β^(2k)) ≤ 4k q sin²θ Λ^(2k)
                            ≤ (4kq/m²) Λ^(2k−2).

Use half of the uniform second-moment bound for the sum of the Λ², and the gap 1/(3a) for the remaining powers. The small top-block scale contributes only O(q² m^−4) or less. It follows that log(P_0/P_s)=t²q/m+O(q/m²)=a²q/m+O_K(q/m²), with the exact Frobenius gap supplying the full first residue correction.

For the endpoint, the transitive determinant polynomial gives

    R_0(t) = [(1+t/m)^m+(1−t/m)^m] / [2 Re(1+it/m)^m].

Uniformly near a, its numerator divided by two is exp(−t²/(2m)) (cosh t+O(m^−2)); its denominator divided by two is exp(t²/(2m)+O(m^−3)) cos(m arctan(t/m)). Put p_0=m tan(a/m). The quotient cos(m arctan(t/m))/(p_0−t) is 1+O_K(m^−2), including at p_0 by continuity: write cosine as a sine of the difference from a and use the derivative of m arctan(t/m). Thus P_0(t)=cosh(a)[1−a²/m+O_K(m^−2)]. Combining the endpoint and segment estimates proves the residue formula.

The pole shift for the midpoint, q=1/4, is a³/(4m²) relative to the endpoints, at the same scale as the critical window itself. In contrast, changing the regularized residue first costs only order 1/m. Tracking either one alone therefore misses part of the finite two-sheet effect.

## Replay

The numerical checks evaluate the regularized product directly, including exactly at the moving pole. They cover 80 samples at five widths and four q values. The Taylor and product estimates above are analytic.

```js
const a=Math.PI/2, C=Math.cosh(a), qs=[0,1/32,1/8,1/4], ms=[25,49,101,201,401];
let checks=0,worstPole=0,worstResidue=0;
function fractions(q,theta){
 const u=q*Math.sin(theta)**2,h=(1+Math.sqrt(1-4*u))/2;
 return [h,u/h];
}
function reg(m,q,t){
 let log=0;
 for(let l=1;l<m;l+=2){
  const th=a*l/m,L=1/(m*Math.tan(th)),[x,y]=fractions(q,th);
  for(const [j,f] of [x,y].entries()){
   if(l===1&&j===0){
    const p=1/(L*f);log+=Math.log((p*p+t*t)/(p+t));
   }else{
    const z=(t*L*f)**2;log+=Math.log1p(z)-Math.log1p(-z);
   }
  }
 }
 return Math.exp(log);
}
for(const m of ms)for(const q of qs){
 const [x]=fractions(q,a/m),p=m*Math.tan(a/m)/x;
 const p4=a+a**3*(1/3+q)/m**2+a**5*(2/15+2*q*q)/m**4;
 const e=Math.abs(p-p4)*m**6;
 worstPole=Math.max(e,worstPole);
 if(e>100)throw Error("pole coefficients");
 for(const t of [a-2/m**2,a,a+1/m**2,p]){
  const err=Math.abs(reg(m,q,t)/C-1+a*a*(1+q)/m)*m*m;
  worstResidue=Math.max(err,worstResidue);
  if(err>20)throw Error("residue coefficient");
  checks++;
 }
}
console.log({checks,worstPole,worstResidue});
```
