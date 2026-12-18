# Four rational views: every triangle and the Ptolemy identity pass, yet gluing fails

This is the next actual test from the [primitive three-view law](./first-25-farey-triangle-three-view-gluing-law.md), and an exact analogue of the [archive's coherence-versus-cost distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). Its largest determinant label is only 6.

Prescribe positive minors D_ij for the four columns, listed as (12,13,23,14,24,34):

    (3, 3, 3, 3, 6, 3).

All four triangle faces admit primitive realizations: their unordered labels are (3,3,3) or (3,3,6). The Ptolemy/Plücker identity also holds: D12·D34+D14·D23 = 3·3+3·3 = D13·D24. But there is no simultaneously primitive quadruple.

Normalize the common edge as v1=(1,0), v2=(k,3), k a unit mod 3. The minors determine v3=(k−1,3) and v4=(k−2,3). The third column is primitive only at k=2, while the fourth is primitive only at k=1. This is an obstruction on one marked edge; allowing each face to pick its own representative erases it. Dropping primitivity but not integrality gives an exact repair price: either k makes precisely one of the two columns have content 3, so the minimum product of contents is **3**. The arithmetic defect can be carried with the two allowed charts instead of pretending that the rational Ptolemy relation repairs it.

## General common-edge criterion and arithmetic price

For r columns with a marked first edge of determinant n, write b_i=D1i and d_i=D2i. After normalizing v1=(1,0), v2=(k,n), the remaining columns must be

    v_i=((k b_i−d_i)/n,b_i),  i≥3,   gcd(k,n)=1.

Ask for all Ptolemy identities n D_ij=b_i d_j−d_i b_j for i,j≥3. If they fail, there is no realization. If they hold, an integral primitive realization is equivalent to a **single** k in every integrality and primitivity set. For p^γ||n the local integrality condition is v_p(kb_i−d_i)≥γ and the local defect of column i is

    min(v_p(b_i), v_p(kb_i−d_i)−γ).

This minimum is independent of changing the representative k mod p^γ. At a prime not dividing n, the valuation of each content is the fixed min(v_p(b_i),v_p(d_i)). Consequently the least feasible product of contents factors exactly into independent local minimizations *over a shared k across columns at each prime*. If no integrality-compatible k exists at some prime, this repair is impossible too. The example needs one unit of 3-adic defect and none at the other primes.

## Minimality in the first-six window (finite replay)

The example is minimal in maximum determinant. This replay checks the entire max-label-≤6 window. In particular it rules out a smaller all-triangles-pass, Ptolemy-pass obstruction; this is not a claim that the witness is the only one.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const triangle=(a,b,c)=>Array.from({length:c},(_,k)=>k).some(k=>
 gcd(k,c)===1&&(a+k*b)%c===0&&gcd((a+k*b)/c,b)===1);
const seen=[];
for(let n=1;n<=6;n++){
 const A=[];
 for(let b=1;b<=6;b++)for(let d=1;d<=6;d++){
  const K=Array.from({length:n},(_,k)=>k).filter(k=>
   gcd(k,n)===1&&(k*b-d)%n===0&&gcd((k*b-d)/n,b)===1);
  if(K.length)A.push({b,d,K});
 }
 for(const u of A)for(const v of A){
  const z=(u.b*v.d-u.d*v.b)/n;
  if(z<=0||z>6||!Number.isInteger(z)||u.K.some(k=>v.K.includes(k)))continue;
  if(triangle(u.b,v.b,z)&&triangle(u.d,v.d,z))
   seen.push([n,u.b,u.d,v.b,v.d,z]);
 }
}
if(seen.length!==2||seen.some(t=>Math.max(...t)!==6))throw Error("smallest obstruction");
```

This recovers the geometric distinction between coherence and arithmetic admissibility: even all four three-view tests and the expected four-view identity need not preserve one primitive frame.
