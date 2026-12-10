# Erdős #7: distinct composite budgets force shallow ternary double collisions

December 10, 2026. Assume a hypothetical distinct odd cover, with ternary depth at most two. Use the live-leaf convention and the [prime-slab conditional product](erdos7_shallow_ternary_prime_slab_debt_erdos_20261210.md) and [five-label classification](erdos7_shallow_ternary_five_label_classification_20261210.md) from the seminar. No bound is imposed on the 5-adic depth or any larger exponent. This is a necessary-condition result only.

At a live leaf, let n be the number of extra residue labels, d the number of cofactors that supply two extra labels there, and a the number of extra labels at cofactor 5 (0, 1 or 2). The following bounds hold.

| a | d=0 | d=1 | d≥2 |
|---|---:|---:|---:|
| 0 | n≥12 | n≥9 | n≥8 |
| 1 | n≥9 | n≥7 | n≥6 |
| 2 | impossible | n≥6 | n≥5 |

Write L for the number of live leaves, R for the number of genuinely repeating cofactors, and D for the sum of d over the live leaves. Then

    4R + 2D ≥ 11L − 8.

In particular if R=10 when five leaves survive, at least **four** cofactor/leaf pairs must supply two extras. If no cofactor ever supplies two extras on a live leaf, then R≥3L−3≥**12**. If, in addition, cofactor 5 never repeats on a live leaf, then R≥3L≥**15**.

## Keep each composite slot separate

Use the primary-only distortion measure of the cited notes. Its extras must cover mass greater than 1463/2000. For each cofactor q write w(q)=q⁻¹∏_{p|q}c_p for its residue-mass upper bound; the exact constants below are the inherited ones. Across prime cofactor slabs, survival costs at least the product ∏(1−m_p w(p)), with m_p extra labels at p, by conditioning on earlier prime coordinates. Composite extras can be added afterward by a union bound. The improvement here is not to reuse the same largest composite weight for each of those slots.

Once the pure 5 labels are priced, fix the number of doubled and singleton cofactors separately for primes and composites. The largest bound uses doubles at the heaviest available distinct cofactors, then singles at the next heaviest. For the sum this is the rearrangement inequality. For the product, comparing weights b≤c gives (1−2c)(1−b)≤(1−c)(1−2b), and replacing an occupied slot by an unoccupied heavier one can only lower survival. Composite prime powers are in the composite list.

The replay exhausts the boundary budgets at a=0, 1; for a=2, five extras necessarily include a second doubled cofactor by the prior classification. The six largest masses in the excluded boundary cases, in order below, are <0.711090, 0.722523, 0.724064, 0.728314, 0.730107 and 0.678718. All smaller budgets follow by monotonicity (the relaxation allows new distinct singleton labels). The tail uses the earlier w(q)≤q^(-3/4) bound, verified against the 15th retained slot in both lists.

## Global charge

The table gives n+2d≥11−2a on every live leaf. The five-cofactor extras sum to at most four over all leaves. In fact, for each cofactor the first active rule costs no extras, and higher depths 1 and 2 have capacities three and one leaves, respectively; if the bare rule is absent the only possible extra activations are at depth 2. Therefore the sum of n is at most 4R. Summing proves the tradeoff. If D=0, the sharper per-leaf bound is n≥12−3a, yielding the two pure singleton conclusions. At least five leaves survive the two pure powers of 3.

## Exact replay (Node.js)

```js
const F=(a,b=1)=>[BigInt(a),BigInt(b)], add=([a,b],[c,d])=>[a*d+b*c,b*d], mul=([a,b],[c,d])=>[a*c,b*d], inv=([a,b])=>[b-a,b], lt=([a,b],[c,d])=>a*d<c*b;
const cp=p=>p===5?750:p<25?700:p<100?670:600;
const P=[],C=[];
for(let q=5;q<=20000;q+=2)if(q%3){
 let n=q,w=F(1,q);
 for(let p=5;p*p<=n;p+=2)if(n%p===0){w=mul(w,F(1000,cp(p)));while(n%p===0)n/=p;}
 if(n>1)w=mul(w,F(1000,cp(n)));
 (n===q?P:C).push(w);
}
const cmp=(a,b)=>lt(a,b)?1:lt(b,a)?-1:0;
P.sort(cmp);C.sort(cmp);
for(const list of [P,C]){
 const [a,b]=list[14];if(a**4n*20000n**3n<=b**4n)throw Error('unsafe tail');
}
const limit=F(1463,2000);

function bound(a,n,D){
 let best=F(0);
 for(let dp=0;dp<=D;dp++)for(let dc=0;dc+dp<=D;dc++)for(let sp=0;sp<=n;sp++){
  const sc=n-a-2*(dp+dc)-sp;if(sc<0)continue;
  let p=inv(mul(F(a),P[0]));
  for(let i=1;i<=dp+sp;i++)p=mul(p,inv(mul(F(i<=dp?2:1),P[i])));
  let m=inv(p);for(let i=0;i<dc+sc;i++)m=add(m,mul(F(i<dc?2:1),C[i]));
  if(lt(best,m))best=m;
 }
 return best;
}
for(const [a,n,d] of [[0,11,0],[0,8,1],[0,7,3],[1,8,0],[1,6,1],[1,5,2]]){
 const m=bound(a,n,d);if(!lt(m,limit))throw Error('survival allowed');
 console.log(a,n,d,Number(m[0])/Number(m[1]));
}
```
