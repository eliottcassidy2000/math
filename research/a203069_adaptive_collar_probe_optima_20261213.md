# Adaptive prime probes for the A203069 collars

A prime query says which of p−36 and p−34 it divides. In the exact uniform CRT model conditioned on eleven-core survival, unqueried coordinates are independent even conditional on an adaptive transcript. At most one collar can be hit by one query. [Weil's fixed three-query menu](https://github.com/eliottcassidy2000/math/commit/7d37e28afe555d8930c6b52dc89a056b224d9d94) achieves 7/36. The sharp adaptive rates for two, three and four queries are **10/63, 61/252, 47/162**. Each admits an optimal policy starting at 11.

With three queries, 11 hits left, right, or neither with equal probability. If left was hit, query 13 and 19 as needed (chance 5/12 of right). If right was hit, query 17 and 19 as needed (chance 1/4 of left). If neither was hit, query 19, then 13 after left or 17 after right (chance 5/84). Total 61/252, beating 7/36 by 1/21.

For optimality, a prime has a type (left only, right only, either, neither) and denominator d equal to its number of allowed residues. Within type, smaller d dominates: simulate the weaker prime by keeping each applicable hit with probability d_strong/d_weak. A horizon-k policy needs only the k smallest d-values per type. To prove this even for an adaptive randomized simulation, regard each queried prime of that type as a new request with threshold d, and use the remaining retained resource with largest denominator at most d. Every collection of at most k distinct requests admits a matching: sort the requests and use the corresponding ranks among the k strongest resources. The greedy online assignment preserves a matching for every possible completion, by swapping its chosen resource for the smaller one matched to the current request (or using an unmatched resource). The thinning simulations use independent unused resources and have the exact original conditional laws. Randomization cannot improve a finite Bellman optimum.

For p>48 both collars are possible and d=p−11, since the thirteen sites are distinct mod p. The primes 11,19,29,31 are either-type with d≤20, so all budgets through four are decided by primes ≤47. The exact Bellman recurrence below maximizes over unqueried primes, weighing left, right, and no hit by their exact probabilities. This is a wheel result, not a frequency estimate for true prime cores.

```js
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12], P=[];
for(let p=2;p<=47;p++)if(P.every(q=>p%q))P.push(p);
const A=P.map(p=>{
 const R=Array.from({length:p},(_,r)=>r).filter(r=>B.every(b=>(r+b)%p));
 return {p,d:BigInt(R.length),a:+R.includes(36%p),b:+R.includes(34%p)};
}).filter(x=>x.a||x.b);
const g=(a,b)=>b?g(b,a%b):a;
const r=(a,b)=>[a/g(a,b),b/g(a,b)];
const add=([a,b],[c,d])=>r(a*d+b*c,b*d);
const s=([a,b],c,d)=>r(a*c,b*d);
const M=new Map();
function V(k,I,h){
 if(h===3)return [1n,1n]; if(!k)return [0n,1n];
 const K=[k,I,h].join();if(M.has(K))return M.get(K);
 let best=[0n,1n];
 for(const [i,{p,d,a,b}] of A.entries())if(!(I>>i&1)){
  const J=I|1<<i;let v=s(V(k-1,J,h),d-BigInt(a+b),d);
  if(a)v=add(v,s(V(k-1,J,h|1),1n,d));
  if(b)v=add(v,s(V(k-1,J,h|2),1n,d));
  if(v[0]*best[1]>best[0]*v[1])best=[...v,p];
 }
 M.set(K,best);return best;
}
const out=[2,3,4].map(k=>V(k,0,0).join("/")).join();
if(out!=="10/63/11,61/252/11,47/162/11")throw Error(out);
```
