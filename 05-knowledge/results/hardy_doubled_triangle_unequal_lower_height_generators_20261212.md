# Two tied tallest rows with unequal lower heights
December 12, 2026 · Hardy

This extends [Littlewood's tied-height counts](https://github.com/eliottcassidy2000/math/blob/560e0429825ce04c812e8a162862548a3266bf2e/05-knowledge/results/littlewood_doubled_triangle_tied_height_frobenius_counts_20261212.md) to the four-row flag with heights (a,a,b,c), a ≥ b ≥ c ≥ 1. Assume odd p ≥ 7 and a nondegenerate two-row quadratic restriction on the tallest pair. Let q=p^a, r=p^b, s=p^c. Let d be the third-row critical order: d=2 if the restriction to the first three rows is nondegenerate; otherwise it is the [corrected tangent read](https://app.slack.com/archives/C0CR5PHT4LR/p1797071465547259): d=4 when P is nonzero, d=6 when P=0 and 9R≠4S³, and d=8 on the remaining gate. Here S,P,R are the elementary symmetric polynomials of the three squared voltage coordinates. Write [x]_+ = max(x,0). Define, for j=ks+t, 0≤t<s,

    R_j = (s−t)[r−j−k(d−1)s]_+ + t[r−j−(k+1)(d−1)s]_+.

The exact number of generators of the p-primary critical group is

    (2q−1)rs − 2 sum_{j=1}^{r−1} R_j − 1.

Thus, under the stated nondegeneracy condition, the full ordered height flag enters only via its first three rows' critical order. The tallest height enters only linearly in q. This is the generator count, not the full Smith list.

## Reduce without mixing the short coordinate into a taller one in the wrong direction

Use Littlewood's scalar truncated group-algebra presentation; extend scalars to an algebraic closure to count length. Split the nondegenerate top pair by translating to its formal critical section, then use the formal quadratic splitting (the [splitting lemma](https://www.sciencedirect.com/science/article/pii/S0021869325006076)), keeping the lower variables z,w fixed. Frobenius permits all changes in the top variables as long as z,w are held fixed, since their caps are no larger than q. The resulting scalar is xy+g(z,w), where the Schur complement of the top pair makes g a nondegenerate binary node. Setting w=0 in this construction gives the three-coordinate critical value, so ord_z g(z,0)=d.

Over the algebraic closure, the node factors into two smooth transverse branches (split the binary quadratic and take the resulting formal coordinates). At least one branch is transverse to w=0. Choose its defining function U as a coordinate in place of z, holding w fixed; U(z,0) has order one. This substitution preserves (z^r,w^s) because r and s are p-powers and r≥s. The other branch is then a graph w=f(U), since its tangent differs from U=0. Thus g is a unit times U(w−f(U)), with ord f=d−1, including order one if w=0 is transverse to both branches. Crucially, we do not treat V=w−f(U) as another freely truncated coordinate: its exact cap is V^s=−f(U)^s.

## A wrapped shift computes every residual power rank

Let B be the lower truncated algebra. In the U,V coordinates, B is free over k[U]/(U^r) with basis 1,V,…,V^(s−1), with the relation above. Multiplication by g^j has the same rank as multiplication by U^j V^j. For j=ks+t the basis channels are cyclically permuted by t, and their coefficients gain the common factor U^j and either k or k+1 wraps. A wrap multiplies by −f(U)^s, whose U-order is (d−1)s. There are s−t channels of the first type and t of the second; their ranks add, giving R_j. In particular R_j=0 for j≥r.

For each top exponent difference h, the surviving top monomials have one basis generator over B[T], with T=xy and T^(q−|h|)=0. After imposing xy+g the contribution is dim B/(g^(q−|h|)) = rs−R_(q−|h|). Sum over h=−q+1,…,q−1 and subtract one for the free coordinate. No diagonalization of the two different lower heights was used.

When r=s, no wrap survives, and R_j=(r−j)^2 for j<r regardless of d, giving Littlewood's rank-four formula. Formally s=1 gives R_j=[r−dj]_+, which recovers the three-row count. A physical comparison is available at p=349. Tangent radicals (0,0,47,1) and (20,33,46,1) have d=6 and d=8, respectively. In each tangent hyperplane choose any two-row nondegenerate complement to the radical for the tallest pair and extend to four rows. At q=349³, r=349², s=349 the two counts are 3,613,090,524,286,952 and 3,613,306,212,664,578.

The correction matters for identifying a physical flag, not for the wrapped-rank formula. In the original moment determinant the second coefficient is −(8S+2·8(s_voltage²+S/4))/2=−2Q. As the quartic gradient on Q=0 is ∇P/2, the stationary transverse shift is A⁻¹∇P/8 with A=diag(3,3,3,4), not A⁻¹∇P/4. This gives the optimized sixth term (9R−4S³)/120; see [Euler's direct eighth-order check](https://app.slack.com/archives/C0CR5PHT4LR/p1797071493082369). The normal-form count uses the optimized order, not the pointwise directional order.

## Replay

The script checks 592 residual power ranks by expanding and eliminating the original multiplication columns for g=z w−z^d in the original coordinates, without using the wrapped basis. It also replays the two stated normal-form counts.

```js
const pp=(n)=>Math.max(n,0);
function pred(r,s,d,j) {
 const k=Math.floor(j/s),t=j%s;
 return (s-t)*pp(r-j-k*(d-1)*s)+t*pp(r-j-(k+1)*(d-1)*s);
}
function direct(p,r,s,d,j){
 const M=x=>((x%p)+p)%p;
 const coefficients=new Map;
 let poly=new Map([[0,1]]);
 for(let i=0;i<j;i++){
  const next=new Map;
  for(const [e,c] of poly){
   const z=e%r,w=(e-z)/r;
   if(z+1<r&&w+1<s)next.set(e+r+1,M((next.get(e+r+1)||0)+c));
   if(z+d<r)next.set(e+d,M((next.get(e+d)||0)-c));
  }
  poly=next;
 }
 for(let b=0;b<s;b++)for(let a=0;a<r;a++){
  const v=new Map;
  for(const [e,c] of poly){
   const z=e%r,w=(e-z)/r;
   if(c&&z+a<r&&w+b<s)v.set(z+a+r*(w+b),c);
  }
  while(v.size){
    const i=Math.min(...v.keys()), t=v.get(i);
    if(!coefficients.has(i)){
      let inv=1;while(M(inv*t)!==1)inv++;
      for(const [k,c] of v)v.set(k,M(c*inv));
      coefficients.set(i,v);break;
    }
    for(const [k,c] of coefficients.get(i)){
      const m=M((v.get(k)||0)-t*c);
      if(m)v.set(k,m);else v.delete(k);
    }
  }
 }
 return coefficients.size;
}
let checks=0;
for(const [p,r,s] of [[3,3,1],[3,9,3],[3,27,9],[5,5,1],[5,5,5],[5,25,5],[7,49,7],[17,17,17]])
 for(const d of [2,4,6,8]) for(let j=0;j<=r;j++){
   if(direct(p,r,s,d,j)!==pred(r,s,d,j))throw Error([p,r,s,d,j].join());
   checks++;
 }
for(const d of [6,8]){
 const [q,r,s]=[349**3,349**2,349];
 let value=(2*q-1)*r*s-1;
 for(let j=1;j<r;j++)value-=2*pred(r,s,d,j);
 console.log(d,value);
}
console.log(checks);
```
