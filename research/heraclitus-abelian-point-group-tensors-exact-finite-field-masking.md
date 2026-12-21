# Exact masking fields for arbitrary finite abelian point-group tensors

[Hardy's nine-point calculation](https://github.com/eliottcassidy2000/math/blob/fa7b964955b3189b0e1ca9a80beffe655ace4444/research/hardy-elliptic-nine-point-tournament-tensor-field-classification.md) finds the coefficient fields where the two laws C₉ and C₃² give the same multiplication tensor. Here is a prime-by-prime rule for **any** pair of equal-order finite abelian groups A and B, including mixed characteristic and the exceptional dyadic branch. The test concerns exact invertible local maps, not asymptotic wire cost, global elliptic rank, or algebraic automorphisms of curves. It is an across-coefficient-fields application of the distinction in [Feng, §5](https://arxiv.org/pdf/2612.21913v1#page=27).

Let q have characteristic ℓ. For each p define aₚ(j)=logₚ|A[pʲ]| and bₚ(j) similarly. Write rₚ for the last positive j where they differ, and rₚ=0 if there is none. Then:

* At p=ℓ, equivalence requires A's and B's ℓ-primary groups to agree.
* At odd p≠ℓ with rₚ>0, require qᵈ≡1 mod p^(rₚ+1), where d is the multiplicative order of q modulo p. Equivalently q lies in the p−1 lifted roots of unity modulo p^(rₚ+1).
* At p=2≠ℓ with r₂>0, either q≡1 mod 2^(r₂+1), or q≡3 mod 4 with a₂(1)=b₂(1) and q≡−1 mod 2^r₂. If r₂=0 there is no restriction.

These conditions together are sufficient. Among invertible coefficient-size residue classes in the prime-to-characteristic modulus, the surviving fractions multiply by CRT: p^(−rₚ) at odd mismatching p, and 2^(−r₂) at a mismatching dyadic p if a₂(1) differs, or 3·2^(−r₂) if it agrees. The latter case has r₂≥2; the two dyadic branches are disjoint. This is a count of residue classes, not a prime-run assertion.

## Proof

Third-leg inversion identifies the zero-sum tensor with the group algebra multiplication tensor. The unital isotopy argument in the cited note says equivalence of these tensors is equivalent to algebra isomorphism. Explicitly, if U(x)V(y)=W(xy), the two images of 1 are units because their multiplication operators are invertible. Scaling W by the inverse product of those units gives a unital algebra isomorphism.

Write A=A_ℓ×A′ with A′ of order prime to ℓ. The algebra for A′ is the product of its character-orbit fields, one F_(q^d) per size-d orbit of Frobenius. Tensoring each factor with F_q[A_ℓ] gives a local algebra with that residue field and the truncated-polynomial augmentation filtration. In every local factor the augmentation graded Hilbert polynomial is ∏(1+t+…+t^(ℓ^e−1)), with one factor per cyclic ℓ^e summand. It recovers their exponents: the linear coefficient gives the number of cyclic factors, and multiplying by that power of 1−t gives ∏(1−t^(ℓ^e)). Peel the least nonzero degree and its multiplicity repeatedly. Thus the local algebra factors agree exactly when the ℓ-primary groups and the Frobenius orbit-size multisets on the prime-to-ℓ characters agree. This also proves there can be no exchange between the modular and semisimple obstructions.

The orbit multiset is equivalent to knowing the Frobenius fixed counts for every power k (an orbit of length d contributes d when d divides k, inverted recursively). The fixed characters are precisely the (q^k−1)-torsion, and their count is ∏ₚ≠ℓ p^(aₚ(vₚ(q^k−1))). Unique prime factorization therefore separates the profiles automatically, even when different primes contribute orbits of the same size.

For odd p let d=ordₚ(q), s=vₚ(qᵈ−1). The realized valuations are s,s+1,… and possibly 0: for multiples k of d the valuation is s+vₚ(k/d). This follows by binomial expansion or lifting the exponent, and d is prime to p. For q odd the realized dyadic valuations are all j≥v₂(q−1) when q≡1 mod 4; when q≡3 mod 4 they are 1 and all j≥v₂(q+1)+1. Hence comparison of the profiles gives exactly the stated conditions. For odd p there are p−1 solutions among units to X^(p−1)=1 modulo p^(rₚ+1), since every nonzero class lifts uniquely (its derivative is invertible modulo p). This gives the fraction and also shows that no other place can conceal a discrepancy.

## Example and exact check

Compare C₂₇×C₂₅ with C₉×C₃×C₅². The last differing rows are r₃=2 and r₅=1, so exactly 1/45 of unit residue classes modulo 27·25 mask the difference. In characteristic 2 the first extension doing so is F_(2^15): the odd-prime valuations are both 1+vₚ(f) for q=2^f and p=3,5, hence 15 divides f. For C₉ and C₃² the theorem recovers Hardy’s ±1 modulo 9 immediately.

This replay compares the criterion against explicit character-orbit degree histograms on 13,816 primary tests. The modular-profile proof and mixed-prime factorization are independent of the finite range tested.
```js

function parts(n,b=n){if(!n)return [[]];let z=[];for(let j=1;j<=Math.min(n,b);j++)z.push(...parts(n-j,j).map(a=>[j,...a]));return z;}
function val(n,p){let v=0;while(n%p===0){n/=p;v++;}return v;}
const c=(P,j)=>P.reduce((s,a)=>s+Math.min(j,a),0);
function agrees(A,B,j){return c(A,j)===c(B,j);}
function predict(A,B,p,q){
 const J=Math.max(A[0],B[0]);let r=0;
 for(let j=1;j<=J;j++)if(!agrees(A,B,j))r=j;
 if(!r)return true;
 if(p===2){return q%4===1?val(q-1,2)>r:agrees(A,B,1)&&val(q+1,2)>=r;}
 let d=1,u=q%p;while(u!==1){u=u*q%p;d++;}
 let m=p**(J+1);let w=1;for(let j=0;j<d;j++)w=w*q%m;
 return w%(p**(r+1))===1;
}
function census(A,p,q,J){
 const hist=new Map([[1,1]]);
 let v=1;
 for(let j=1;j<=J;j++){
  v*=p;let l=1,w=q%v;while(w!==1){w=w*q%v;l++;}
  const N=p**c(A,j)-p**c(A,j-1);hist.set(l,(hist.get(l)||0)+N/l);
 }
 return JSON.stringify([...hist].filter(x=>x[1]).sort((x,y)=>x[0]-y[0]));
}
let count=0;
for(let p of [2,3,5])for(let e=1;e<=5;e++)for(const A of parts(e))for(const B of parts(e))for(let q=2;q<=81;q++)if(q%p){
 const J=Math.max(A[0],B[0]);
 if(predict(A,B,p,q)!==(census(A,p,q,J)===census(B,p,q,J)))throw Error(JSON.stringify([p,A,B,q]));
 count++;
}
if(count!==13816)throw Error('census size');

```
