# A fixed projective SL class can fail to lift after ramification

This concerns the **reduction map on fixed SL-admissible projective classes**, not a prescribed scalar return. It does not contradict [unramified fixed-unit lifting](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e4ffedd102df9d3a6b657f7356c81c504960067/sources/witt-projective-special-linear-unequal-budgets-no-extra-loss.md) or the [ramified v_p(n)=1 lifting result](https://github.com/eliottcassidy2000/math/blob/89b989b9bcd1f1d08ddad8e700d27f6716277c50/research/fermat-projective-witt-ramified-first-p-power-digit-profile-20261215.md). The new obstruction occurs at v_p(n)>1.

## Smallest example in the one-layer construction

Take rank four, K=Q₂(i), L/K unramified quadratic, π=1+i, and σ the nontrivial coefficient automorphism. For j a precision, call a base-field unit admissible if it is a fourth power upstairs modulo π^j. The class y=1+π⁴ modulo π⁵ is admissible. It admits a fixed-field admissible lift at π⁶ (the unique base residue at that precision is 1+π⁴+π⁵), but has **no** fixed-field admissible lift at π⁷ or deeper.

Indeed, all fourth roots are in K. Their distances from 1 have valuation 1 for ±i and 2 for −1. If x is a unit that gives the indicated fourth-power digit, choose a closest root and divide by it, leaving x=1+πz with z mod π outside F₂. One can see this directly: the nearest-root distance of x must be 1, since a larger distance makes x⁴−1 have valuation at least 6. The four root residues at depth one are just the two F₂ possibilities. Conversely x=1+πω with ω mod π in F₄\F₂ yields v(x⁴−1)=4, and its leading coefficient is 1: the two factors with root distance >1 contribute z² and the other two contribute (z−1)², with the unit leading scale 1. Therefore it gives y mod π⁵.

Write u=σ(x)/x. Its leading π digit is 1, so it is congruent to i and −i modulo π². At any unit u whose greatest valuation of distance from a fourth root is D, root factorization gives v(u⁴−1)=D+min(D,2)+2min(D,1). It is at least 6 for u≡±i mod π², so x⁴ mod π⁶ is fixed. [Finite étale descent](https://stacks.math.columbia.edu/tag/0CDQ) of the coefficient ring yields the base residue there. At π⁷, however, the same formula forces u≡±i mod π³. This is impossible: Norm(u)=1 identically by cyclic cancellation, whereas Norm(±i) = −1 differs from 1 already at valuation 2. The contradiction uses only the marked first fourth-power digit and applies to every hypothetical lift, not just the specific x.

For projective matrices use [diag(y,1,1,1)]. It is fixed by σ and it admits a determinant-one representative precisely when y is an upstairs fourth power. Conversely every fixed projective lift can be represented over the fixed coefficient ring, by descent of the invariant matrix line over the finite étale truncated extension; fixing the old projective class fixes its determinant modulo π⁵ up to a fixed-unit fourth power (divide by the old scalar in the base). Thus the example is a genuine failure of stabilizer reduction at rank four. It is not only a missing scalar representative for an unrelated clock.

## General delayed digit in the resolved-root band

Let L/K be any finite unramified cyclic extension of degree m and v_p(m)=b. Let a≥j>b≥1. Use normalized valuation v(π)=1, and suppose all p^a-th roots with v(ζ−1)≥1 lie in K. This includes the first resolvable cyclotomic band described in [Weil's root-distance formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b508e359a418d07015ee444a3ff6a273b86c2631/sources/witt-higher-order-scalar-return-cyclotomic-resolution.md); in particular it applies if the relevant roots all lie in K. Write c_i=e/((p−1)p^(i−1)), d=c_j≥1, and set
```
F(D)=D+Σ_(i=1)^a φ(p^i)min(D,c_i).
```
There is a fixed-field unit class modulo π^(F(d)+1), congruent to 1 through depth F(d), which is an ambient p^a-th power there but whose greatest admissible fixed-field lift precision is **F(p^b d)**. This is an obstruction to lifting a *given fixed class*, distinct from whether an individual scalar norm return can be corrected.

For proof, choose a primitive p^j-th root κ in K. Then Norm(κ)=κ^m has v(κ^m−1)=p^b d. Put D=p^b d. The unramified norm maps the unit group U_D(L) onto U_D(K) (the successive coefficient traces are onto). Choose w∈U_D(L) with norm κ^(−m), and set u=κw, of norm 1. Hilbert 90 gives u=σ(x)/x with x a unit (adjust its valuation by a base uniformizer). Since u∈U_d, rescale x by a fixed unit to arrange x∈U_d; invariants modulo π^d descend exactly. If z=(x−1)/π^d mod π and θ=(κ−1)/π^d mod π, then σ(z)−z=θ≠0. The normalized root residues at depth d are θF_p, all fixed. Thus x has closest-root distance d and x^(p^a)−1 has valuation F(d). Also σ(x^(p^a))/x^(p^a)=u^(p^a) is 1 modulo π^F(D), since u lies within depth D of κ. This produces the claimed fixed class and its lift.

To see that no higher precision can lift the class, divide any proposed root x′ by a closest root in K, putting it in U_d without changing its p^a-th power. Root factorization shows that the leading coefficient of (x′^(p^a)−1)/π^F(d) is the same nonzero fixed scalar times
```
(z′^p−θ^(p−1)z′)^(p^(j−1)).
```
Roots closer to 1 than a unit do not cause an extra residue: precisely the μ_(p^j) factors with distance ≥d give the p residue classes θF_p each repeated p^(j−1) times; more distant root factors contribute a constant. The resulting leading polynomial has coefficients in the base residue field. Equality with the marked digit forces z′−z∈θF_p, so σ(z′)−z′=θ. Hence u′=σ(x′)/x′ has normalized leading term θ. Lifting beyond F(D) would require u′ within depth D+1 of a genuine root κ′. Such a root has the same depth-d residue θ and therefore order p^j, since any root of strictly different order has different distance from 1. Its norm differs from 1 at exactly D, while the norm of the remaining unit is 1 mod π^(D+1). This contradicts Norm(u′)=1. The argument uses Weil's resolved nearest-root criterion, not the presence of all unresolvable higher roots in the field.

## Exact Gaussian replay

The output uses low-to-high uniformizer digits. Digits 0 and 1 lie in the fixed field, while 2 and 3 use the unramified root ω.
```js
function gaussianFixedFourth(max=8){
 const add=(x,y)=>x.map((v,i)=>v+y[i]);
 const G=(a,b,c,d)=>[a*c-b*d,a*d+b*c];
 function mul(x,y){
  const [a,b]=G(x[0],x[1],y[0],y[1]),[c,d]=G(x[2],x[3],y[2],y[3]);
  const [u,v]=G(x[0],x[1],y[2],y[3]),[s,t]=G(x[2],x[3],y[0],y[1]);
  return [a-c,b-d,u+s-c,v+t-d];
 }
 const pi=[1,1,0,0],one=[1,0,0,0],zero=[0,0,0,0];
 function digits(x,k){
   let [a,b,c,d]=x;const s=[];
   for(let t=0;t<k;t++){
      const r=(a+b)&1,w=(c+d)&1; s.push(r+2*w);
      [a,b,c,d]=[(a-r+b)/2,(b-a+r)/2,(c-w+d)/2,(d-c+w)/2];
   }
   return s;
 }
 const result=[];
 function fourth(x){const y=mul(x,x);return mul(y,y);}
 for(let k=5;k<=max;k++){
   const Y=new Set();
   function visit(x,e,j){
     if(j===k){const z=digits(fourth(x),k);if(z[0]===1&&z.slice(1,4).every(v=>v===0)&&z[4]===1&&z.every(v=>v<2))Y.add(z.join(""));return;}
     const f=mul(e,pi);
     for(const a of [0,1])for(const b of [0,1])visit(add(x,mul(e,[a,0,b,0])),f,j+1);
   }
   visit(one,pi,1);result.push([k,[...Y].sort()]);
 }
 return result;
}
const got=gaussianFixedFourth();
if(JSON.stringify(got)!=='[[5,["10001"]],[6,["100011"]],[7,[]],[8,[]]]')throw got;
```
