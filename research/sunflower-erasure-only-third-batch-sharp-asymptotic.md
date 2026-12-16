# Three feedback batches reduce the erasure surcharge from quadratic to order e^(3/2)

The [balanced erasure-only recurrence](https://github.com/eliottcassidy2000/math/blob/299ffc7c6580b007cfcd7d5771a097674cafe2a6/research/sunflower-erasure-only-exact-batch-recurrence.md) gives the exact worst-case cost F_r(m,e) for m disjoint petals, e located erasures, and at most r batches. Here a petal is the private set of flags for one rival; there are no wrong bits or shared flags. Once m is sufficiently large, the cost is m plus an overhead depending only on e and r.

For e≥1 put A₂=floor((e+1)^2/4), b=floor((e+1)/2). For r≥3 put
[
 A_r(e)=max_{0le kle e}F_{r-1}(k,e-k).
]
Then **F_r(m,e)=m+A_r(e)** whenever m≥A₂+b+(r−2)e. One initial read per petal is optimal in this range. In particular
[
 A_3(e)=rac{2}{3sqrt3}e^{3/2}+O(e).
]
The adversary's asymptotically hardest first split leaves about one third of the erasure budget as surviving petals, not all or half of it.

## Exact plateau

The two-batch case is the sharp large-m result in the preceding note. The one-query-per-petal opening gives the upper bound in all later rounds: if k rivals remain, they cost at least k erasures, leaving at most e−k for the remaining batches.

We use the padding inequality F_r(x+z,E)≥F_r(x,E)+z. To prove it, simulate any procedure for x+z rivals while making the z auxiliary petals return truthful zeros. On every all-zero/erased transcript leading to a center answer, each auxiliary petal needs a nonerased read to rule it out. Thus the simulated procedure, stopped immediately on a genuine one, has worst-case cost at most the original bound minus z and uses no more rounds. It uses no extra rounds to simulate known zero replies.

For the lower bound let k maximize A_r, and consider a balanced opening of T reads. If T≤m and T≥k, there are z=m−T unqueried petals. Erase k one-read petals, retaining k+z rivals with e−k erasures left. Padding forces at least z+A_r tail reads. If T<k then z≥m−e, beyond the induction threshold for r−1. Keep all z unqueried rivals without spending an erasure. The tail costs z+A_(r−1)≥z+A_r, since the values F decrease as rounds increase. If T>m and T<m+A_r, then at least k petals still receive one read, since A_r≤A₂ and m≥A₂+e for r≥3. Erasing those gives the same A_r lower bound on the tail. Larger openings already cost m+A_r. This completes the induction.

## The third-round constant

For k≥1 and E≥0,
[
 lfloorsqrt kfloor(E+1)le F_2(k,E)le (E+1)sqrt k+k.
]
For the lower bound choose h=floor(sqrt(k)); the sum of the h cheapest first allocations is at most hT/k. Even if that sum exceeds E, the zero lower bound on the tail still implies total cost at least T+h(E+1−hT/k)≥h(E+1). For the upper bound put ceil((E+1)/(2sqrt(k))) reads on each petal. With q reads per petal the tail is at most (E+1)^2/(4q), by maximizing h(E+1−qh). The ceiling adds at most k to the continuous optimum. Therefore F₂(k,e−k)=(e−k+1)sqrt(k)+O(e) uniformly for 1≤k≤e. Its maximum is obtained to leading order at k≈e/3 and has the constant above. This is a sharp leading term in the read model, not a result about prime occurrences.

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

const M=new Map();
for(let e=1;e<=10;e++)for(let r=3;r<=5;r++){
 const a=Math.floor((e+1)**2/4),b=Math.floor((e+1)/2);
 const C=Math.max(...Array.from({length:e+1},(_,k)=>value(k,e-k,r-1,M)));
 for(let m=a+b+(r-2)*e;m<=a+b+(r-2)*e+3;m++)if(value(m,e,r,M)!==m+C)throw Error([e,r,m,C]);
}

```
