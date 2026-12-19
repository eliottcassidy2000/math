# Five marked words first fit at radius 4/9

In the uniform active ternary register of the [three- and four-word calculation](./cubic-three-torsion-list-radius-three-four-marked-words.md), the least common-ball radius over all five-point shapes is **4/9**. The five-vertex affine simplex realizes it when the source rank is at least four. A weighted plurality test is needed in rank three: the unweighted test can suggest a radius below 4/9.

For each list give the five words nonnegative weights, and normalize by their sum. Any center's mean weighted agreement is at most the expected largest symbol weight in a coordinate, so its worst disagreement is at least one minus that maximum. Translate and map an affine basis to 0,e₁,…,e_d. Only ranks d=2,3,4 are possible. The following tiny exact replay checks every completion of that basis. With all weights one, summed plurality over the 3^d functionals is at most (25/9)3^d except for five normalized rank-three completions. For every exceptional completion, doubling a single word's weight lowers the normalized agreement bound to at most 5/9. Thus every shape costs at least 4/9. The bound does not require simultaneous optimality for the separate word agreements.

For the simplex, up to common translation the five symbols have the occupancy law of five independent ternary draws. Among 243 draws, maximum occupancies 2,3,4,5 occur 90,120,30,3 times. The mean maximum is 25/9. Choosing uniformly among plurality ties gives every word the same agreement by symmetry, attaining 5/9. At finite size one can round the allocations among finitely many projected types as in the three- and four-word argument; the bank transfer takes the discriminant limit first, and then lets the bank size grow. If using all positions rather than the active ones, multiply the ideal radius by the activity fraction, with the same vanishing discrepancy. This is a marked Hamming comparison, not a new class-group distribution.

```js
let results=[];
for(let d=2;d<=4;d++){
 const V=Array.from({length:3**d},(_,n)=>Array.from({length:d},()=>{const z=n%3;n=(n-z)/3;return z;}));
 const A=[0,...Array.from({length:d},(_,i)=>3**i)];let totals={};
 function run(B,start){
  if(B.length<5){for(let j=start;j<V.length;j++)if(!A.includes(j))run([...B,j],j+1);return;}
  const row=V.map(u=>B.map(i=>V[i].reduce((s,x,j)=>s+x*u[j],0)%3));
  const price=w=>row.reduce((z,r)=>{const c=[0,0,0];r.forEach((v,j)=>c[v]+=w[j]);return z+Math.max(...c);},0);
  const s=price([1,1,1,1,1]);totals[s]=(totals[s]??0)+1;
  if(9*s<=25*V.length)return;
  if(!B.some((_,i)=>9*price(B.map((_,j)=>1+(i===j)))<=30*V.length))throw [B,s];
 }
 run(A,0);results.push([d,totals]);
}
if(JSON.stringify(results)!=='[[2,{"23":9,"25":6}],[3,{"73":12,"75":6,"77":5}],[4,{"225":1}]]')throw results;
```
