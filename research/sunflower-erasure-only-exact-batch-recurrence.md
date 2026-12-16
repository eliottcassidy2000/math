# Balanced opening theorem for batched erasure-only sunflowers

The [sunflower formula with lies and erasures](https://github.com/eliottcassidy2000/math/blob/600765b3a7491185886aa96c5985c798fe52f59f/research/weil-centered-sunflower-false-flags-and-located-erasures.md) prices fully sequential feedback. With no wrong bits but e located erasures, limiting feedback to batches creates a new exact tradeoff. For m disjoint petals, the optimal one-batch cost is m(e+1) and the unrestricted cost is m+e. With eight petals and six erasures, the exact costs with one, two, three and four batches are **56, 20, 15, 14**, respectively.

## Exact recurrence

Let F_r(m,e) be the optimal worst-case number of reads with at most r batches, up to e erasures, no shared flags, and each of m petals stocked with at least e+1 distinct coordinates. The task is to decide all-zero center versus any one rival. Set F_1(m,e)=m(e+1) and F_r(0,e)=0.

Fix a first batch of T queries, and write T=mq+u with 0≤u<m. An optimal allocation at this T is balanced: m−u petals get q reads and u petals get q+1. For this opening let S_k=kq+max(0,k−m+u), the total of the k smallest allocations. Then for r≥2,
[
 F_r(m,e)=min_{0le Tle m(e+1)}
 left(T+max_{0le kle m, S_kle e} F_{r-1}(k,e-S_k)ight).
]

Any reported one resolves the decision. Along an all-zero nonerased transcript, a rival survives exactly when every queried flag on its petal was erased. To retain k specified rivals costs the total of their allocations in erasures. For a fixed k the adversary chooses the k cheapest, spending S_k and leaving e−S_k; extra erased flags can only make the tail easier. If more than k petals were never queried, retaining all those free petals is at least as bad, so the unrestricted max over k in the formula is still exact. Surviving petals retain enough fresh coordinates because the erasures already spent include their queried counts. The same reasoning shows the value is independent of physical stock above e+1: an opening needs no more than e+1 coordinates per petal to rule it out.

For any total T, balancing maximizes every smallest-k prefix sum at once: whenever two allocations differ by at least two, moving one query from the larger to the smaller cannot decrease any such sum. The tail cost is monotone in the remaining erasure budget, proving the balanced-opening optimum. This is an exact reduction to one integer choice per state, not just an upper bound from a convenient symmetric policy.

With s shared flags and each private petal initially stocked with at least e+1 flags, one can use the same argument: a nonerased shared bit decides immediately. On any continuing branch all b shared reads in the first batch have been erased, so replace the continuation by the state (r−1,k,e−b−S_k,s−b). Minimize over b≤min(s,e) and balanced T, or stop in one batch using e+1 shared reads if available. The one-batch cost with a shared core is min(s,e+1)+m·max(0,e+1−s). The recurrence as stated assumes that stronger private-stock condition, which is inherited on every unresolved branch. The weaker feasibility condition is just that each petal plus the shared core has at least e+1 flags.

## Quadratic two-batch surcharge once there are enough petals

Put A=floor((e+1)^2/4) and j=floor((e+1)/2). For e≥1 and m≥A+j,
[
 F_2(m,e)=m+A.
]
One read per petal makes the second batch cost at most max_k k(e+1−k)=A. For the lower bound it is enough to consider balanced openings. For T≤m, there are z=m−T unqueried petals. If T≥j, erase j of the one-query petals, leaving z+j rivals; the total is at least m+A+z(e−j). If T<j, even keeping all the unqueried petals without erasing a single reply gives at least m+e(m−T)≥m+A. For m<T<m+A there are still at least j one-query petals, and erasing their first reports already forces a tail of A. Larger T alone costs at least m+A. Thus the fully sequential surcharge e becomes quadratic under two batches in this regime. This is an observation-model result, not a consequence about actual prime gaps.

The replay checks the recurrence against direct labelled batch enumeration on 168 small unequal-stock instances.

```js
function value(m,e,r,M=new Map()){
 if(!m)return 0;
 if(r===1)return m*(e+1);
 const key=m+'/'+e+'/'+r;if(M.has(key))return M.get(key);
 let best=Infinity;
 for(let T=0;T<=m*(e+1);T++){
  const q=Math.floor(T/m),u=T%m;let rest=0;
  for(let k=1;k<=m;k++){
   const z=k*q+Math.max(0,k-m+u);
   if(z<=e)rest=Math.max(rest,value(k,e-z,r-1,M));
  }
  best=Math.min(best,T+rest);
 }
 M.set(key,best);return best;
}
function brute(A,e,r){
 if(!A.length)return 0;
 if(!r)return Infinity;
 let optimum=Infinity;
 function pick(B){
  if(B.length<A.length){
   for(let b=0;b<=A[B.length];b++)pick([...B,b]);return;
  }
  const cost=B.reduce((s,b)=>s+b,0);
  if(cost>=optimum)return;
  let worst=0;
  for(let u=0;u<2**A.length;u++){
   let used=0,V=[],okay=true;
   for(let i=0;i<A.length;i++){
    if(u>>i&1){used+=B[i];V.push(A[i]-B[i]);}
    else if(!B[i])okay=false;
   }
   if(okay&&used<=e)worst=Math.max(worst,brute(V,e-used,r-1));
  }
  optimum=Math.min(optimum,cost+worst);
 }
 pick([]);return optimum;
}
let checks=0;
for(let m=1;m<=3;m++)for(let e=0;e<=3;e++)for(let r=1;r<=3;r++)for(let b=0;b<2**m;b++){
 const A=Array.from({length:m},(_,i)=>e+1+(b>>i&1));
 if(brute(A,e,r)!==value(m,e,r))throw Error([m,e,r,b]);checks++;
}
if(checks!==168)throw Error('check count');
for(let e=1;e<=10;e++){
 const a=Math.floor((e+1)**2/4),b=Math.floor((e+1)/2);
 for(let m=a+b;m<=a+b+10;m++)if(value(m,e,2)!==m+a)throw Error('large m');
}
if([1,2,3,4].map(r=>value(8,6,r)).join()!=='56,20,15,14')throw Error('example');

```
