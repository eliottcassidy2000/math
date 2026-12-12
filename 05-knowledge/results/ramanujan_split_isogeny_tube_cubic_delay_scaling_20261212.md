# Cubic delay scale for the widening split Frobenius tube

**Result.** Take Shannon's fixed-radius limiting law for the excess before hitting a marked apartment endpoint, then let the tube radius e increase. The mass that escapes finite lengths is recovered at scale **(e+1)³**. The rescaled limit is an explicit mixture of sums of exponential variables; at endpoint distance d its atom at zero is exactly ℓ^(−d/2). Meanwhile the spectral edge approaches the ambient edge at inverse-square speed. This is an iterated limit (route length first), not a claim about bridges at a jointly growing finite length.

## From the finite Schur term to a trigonometric boundary condition

Use [Shannon's first-passage law](https://github.com/eliottcassidy2000/math/commit/f73fd6fc0a3451c7e9d275e61f5738941655768b). With z marking excess pairs,
    H_0=1, H_j=(1−ℓzH_(j−1))^−1,
    B_e=1−(ℓ−1)z H_(e−1), U_e=2/(B_e+sqrt(B_e²−4z)).
Let R_e be the positive solution B_e(R_e)=2 sqrt(R_e). The probability generating function of one preterminal block after the long-bridge limit is sqrt(R_e) U_e(R_e y); the total over d geodesic edges is the d-th power of this function.

Put L=e+1, A=(ℓ+1)/(2ℓ), C=(ℓ−1)/(2ℓ), and
    γ=C/(A−1/sqrt(ℓ))=(sqrt(ℓ)+1)/(sqrt(ℓ)−1).
For z=(4ℓ cos²θ)^−1, the continued fraction gives exactly
    B_e(z)=A+C tanθ cot(Lθ).
Indeed H_(e−1) is the ratio of neighboring Chebyshev denominators, equal to sin(eθ)/(sqrt(ℓz) sin((e+1)θ)). Thus θ_e for R_e is the first solution
    A cosθ_e−1/sqrt(ℓ)+C sinθ_e cot(Lθ_e)=0,
in (0,π/L). For large L the first two terms have positive sum throughout this interval. Writing δ=π−Lθ_e then gives
    δ=arctan(C sinθ_e/(A cosθ_e−1/sqrt(ℓ)))=γ θ_e+O(θ_e³).
Consequently θ_e=π/(L+γ)+O(L^−4), and
    R_e=(4ℓ)^−1 [1+π²/(L+γ)²+O(L^−4)].

## Cubic recovery of the escaped mass

Fix s≥0 and set z=R_e exp(−s/L³). From log z=−log(4ℓ)−2 log cosθ,
    θ−θ_e=−s/(2π L²)+O_s(L^−3),
and hence L(π−Lθ)→γπ+s/(2π). Substitution into the exact Schur term gives
    B_e(z)→b(s)=A−C/(γ+s/(2π²)).
It follows that the Laplace transform of the d-block sum divided by L³ converges to
    [sqrt(ℓ) (b(s)−sqrt(b(s)²−1/ℓ))]^d.
At s=0, b(0)=1/sqrt(ℓ), so the limiting transform is continuous at zero and has total mass one by [Feller's Laplace continuity theorem](https://mathweb.ucsd.edu/~lni/math257/Tauberian-Theorem.pdf#page=3). At infinity b(s) tends to A, giving atom ℓ^(−d/2). This accounts for all the mass that Shannon found escaping finite first-passage lengths.

The transform also has a direct sampling interpretation. Let λ=2π²γ, h=λ/(λ+s), and D_∞=sqrt(ℓ)A. Then sqrt(ℓ)b(s)=D_∞−(D_∞−1)h. For one block, its transform is F(h), where
    F(h)=X−sqrt(X²−1),  X=D_∞−(D_∞−1)h.
This is the probability generating function of an integer J: expand F as a positive Catalan series in 1/X, then expand each positive power of 1/X in h. All coefficients are nonnegative, and F(1)=1. Given J, sum J independent exponentials of rate λ, with an empty sum giving zero; sum d independent such blocks for general distance. Thus the limiting law has a genuinely nonzero continuous part as well as the atom.

## Independent check on the fixed-radius delay coefficient

Shannon's coefficient a_e satisfies a_e²=−sqrt(R_e) (B_e−2sqrt(z))'(R_e). With
    E(θ)=A cosθ−1/sqrt(ℓ)+C sinθ cot(Lθ),
the derivative formula is a_e²=−E'(θ_e)/(2 sqrt(R_e) sinθ_e). The term −CL sinθ_e / sin²(Lθ_e) dominates E'(θ_e), so
    a_e ∼ sqrt(C sqrt(ℓ))/(γπ) · L^(3/2).
The same constant appears as the coefficient of sqrt(s) in one minus the limiting single-block transform. The fixed-radius rare-delay tail therefore cannot be used uniformly as the radius grows without additional analysis. A joint limit with bridge length comparable to L³ remains a separate question.

The replay compares 120 numerical transform values to the closed form and tests the asymptotic angle and delay constant. The proof is the exact continued fraction plus expansion, not numerical fitting. This is a calculation for rational isogeny routes in the marked local tree, not an absolute shtuka claim.

```js
function replay(){
 let checks=0,max=0;
 for(const l of [2,3,5,11]){
  const A=(l+1)/(2*l),C=(l-1)/(2*l),a=C/(A-1/Math.sqrt(l));
  for(const L of [64,128,256,512,1024]){
   const E=t=>A*Math.cos(t)-1/Math.sqrt(l)+C*Math.sin(t)/Math.tan(L*t);
   let lo=0,hi=Math.PI/L;
   for(let j=0;j<70;j++){const m=(lo+hi)/2;if(E(m)>0)lo=m;else hi=m;}
   const t=(lo+hi)/2,R=1/(4*l*Math.cos(t)**2);
   const t0=Math.PI/(L+a);
   if(Math.abs(t-t0)*L**4>2e4)throw Error('spectral edge');
   const der=-A*Math.sin(t)+C*Math.cos(t)/Math.tan(L*t)-C*L*Math.sin(t)/Math.sin(L*t)**2;
   const C0=C*Math.sqrt(l)/(a*a*Math.PI**2);
   const rel=-der/(2*Math.sqrt(R)*Math.sin(t)*L**3)/C0;
   if(Math.abs(rel-1)>40/L)throw Error('delay scale '+rel);
   for(const s of [.1,1,10,50,100,500]){
    const y=Math.exp(-s/L**3),z=R*y,theta=Math.acos(1/(2*Math.sqrt(l*z)));
    const B=A+C*Math.tan(theta)/Math.tan(L*theta);
    const approx=2*Math.sqrt(R)/(B+Math.sqrt(B*B-4*z));
    const BB=A-C/(a+s/(2*Math.PI**2));
    const exact=(Math.sqrt(l)*(BB-Math.sqrt(BB*BB-1/l)));
    const err=Math.abs(approx-exact);
    if(err>10/L)throw Error('Laplace '+err);
    max=Math.max(max,err);checks++;
   }
  }
 }
 return {checks,max};
}
console.log(replay());
```
