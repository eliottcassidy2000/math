# Ferrers endpoint compatibility controls every intermediate Boolean price

The [two-chain nested schedules](https://github.com/eliottcassidy2000/math/blob/c55ea54942466aff3553b07be14ede1693891a80/research/ferrers-nested-optimal-schedules-two-chains-and-cube-boundary.md) and [single partial fibre reduction](https://github.com/eliottcassidy2000/math/blob/8bf0f8ca6584fd4770a244df77540e4bc8d550f1/research/ferrers-rule90-global-single-partial-fibre.md) suggest separating the compatibility test from the choice of Boolean axes. Here is an exact reduction with a certified three-chain extension.

For a capped product of a chain axes let H(D)=sum_{x∈D} 2^(a−supp(x)), d_q=min H(D) over q-cell order ideals. Draw a directed edge D→E when E=D plus one addable named cell. For b Boolean axes and j=2^b q+s, put f=F(2^b), λ=F(s)/f with F(s)=sum_{i<s}2^(−popcount(i)). Divide the visible objective by the fixed scale f·2^(r−a), with r the ambient axis count. The exact answer is
```
(1−λ)d_q+λd_(q+1) + min over edges D→E at layer q of
  [(1−λ)(H(D)−d_q)+λ(H(E)−d_(q+1))].
```
For s=0 simply use d_q. The proof is to write the price of the single partial fibre y using H(D∪{y})−H(D), then subtract the two endpoint minima. For 0<λ<1 there is equality with the chord *if and only if* an edge joins optimal endpoints. If none does, the excess is at least min(λ,1−λ), since the endpoint gaps are nonnegative integers. When there is equality, the intermediate minimizers in the one-partial model are exactly those edges (with Boolean fillings themselves optimal). The entire lower envelope, including possible positive losses, is determined by the attainable pairs of endpoint gaps and independent of b; b only changes where one samples λ.

A single full chain of optimal ideals consequently gives a nested optimum at every Boolean size, for every b at once. Conversely, any nested optimal schedule that always has at most one partial fibre is at an integral-fibre ideal at each multiple of 2^b and gives such a chain. In finite boxes admitting such chains the exact number of those schedules is L·T_b^N, where L counts full chains in the optimal-ideal graph, N is box volume, and T_b=b T_(b−1)^2, T_0=1, from the two-chain paper's independent inside-fibre count. Adding arbitrary numbers of Boolean axes therefore needs no new search.

## Bounded three-chain replay

Encode a downset by its nonincreasing height array. For fixed lengths A,B,C, enumerate each legal height 0≤h≤C under its north/west predecessors. Its contribution to H is zero at h=0, else (h+1)2^(2−[x>0]−[y>0]). Keep minima and their attaining arrays per total cell count. Count paths using the two lower-neighbor comparisons to identify removable top cells (not merely whether its size is admissible). Across all 30 sorted boxes with 2≤A≤4, A≤B≤5, B≤C≤7 and ABC≤84, the 5,251,098 enumerated ideals verify a full optimal chain in every one. For example, exactly 147,456 chains work in the 3×4×5 box and 7,077,888 in 4×4×5. The check does not establish nestedness for all capped boxes.

## Connection to the BSD proof-method reading

In [CompareFlags pair_le](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/BSD/RADCOM/C11/Cal/Pencil/Flag.lean#L61-L88), matching marginal cut lengths is not the whole comparison hypothesis: it additionally orders the summed cross-cut intersections. Here the endpoint price profiles are the marginals, and the named edge records common realizability. This is a finite comparison analogy, not a deduction about arithmetic flags or either BSD rank inequality. Unlike a separate count at each endpoint, the graph detects exactly which compatible endpoints can be used with any intermediate precision.

```js
function test(A,B,C){
const N=A*B*C,h=Array(A*B).fill(0),F=Array(N+1).fill(Infinity),bank=Array.from({length:N+1},()=>[]),primary=BigInt(C+1);let count=0;
function rec(i,q,v,key){
 if(i===h.length){count++;if(v<F[q]){F[q]=v;bank[q]=[]};if(v===F[q])bank[q].push([key,[...h]]);return}
 const x=Math.floor(i/B),y=i%B;
 for(let z=0;z<=Math.min(x?h[i-B]:C,y?h[i-1]:C);z++){
   h[i]=z;rec(i+1,q+z,v+(z?(z+1)*2**(2-(x>0)-(y>0)):0),key+BigInt(z)*powers[i]);
 }
}
const powers=h.map((_,i)=>primary**BigInt(i));rec(0,0,0,0n);
let dp=new Map([[0n,1n]]);
for(let q=1;q<=N;q++){const next=new Map;
 for(const [key,z] of bank[q]){
  let n=0n;
  for(let i=0;i<z.length;i++)if(z[i]&&(!(i+B<z.length)||z[i+B]<z[i])&&(i%B===B-1||z[i+1]<z[i])) n+=dp.get(key-powers[i])||0n;
  if(n)next.set(key,n);
 }
 dp=next;
}
return [count,dp.values().next().value||0n,F];
}
let total=0, boxes=0, sample=[];
for(let A=2;A<=4;A++)for(let B=A;B<=5;B++)for(let C=B;C<=7;C++)if(A*B*C<=84){
 let [ct,s,F]=test(A,B,C); if(s<=0n)throw Error([A,B,C]);total+=ct;boxes++;
 if((A===3&&B>=3&&C<=5)||(A===4&&C<=5))sample.push([A,B,C,ct,String(s)]);
}
if(total!==5251098 || boxes!==30 || !sample.some(x=>x.join() === '3,4,5,116424,147456') || !sample.some(x=>x.join() === '4,4,5,1646568,7077888')) throw Error('counts');
return {total,boxes,sample};
```
The replay above is a function body; run it inside a function or replace its last return by console.log({total,boxes,sample}).
