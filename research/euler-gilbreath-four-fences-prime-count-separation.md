# The four shortest score-six fences separate by prime count alone

The [weighted modulus ranking](https://github.com/eliottcassidy2000/math/blob/031afc3fb85797cdd425e6c62a2fb69c0212bd05/research/gilbreath-span-200-cheapest-among-four-score-six-tapes.md) can be recovered without logarithms or knapsack. The four spans 200,390,392,440 need at least **18,27,27,29 distinct fence primes**, respectively, with no restriction on the primes' sizes. These are unconditional lower bounds on cardinality, not assertions that each is attained.

Use the same exhaustive assignments at primes through 13, including omissions. At a leaf, compute the maximum newly covered site count for each still available prime; sort those capacities descending. If the first j capacities do not add to the number of uncovered sites, j more primes cannot suffice. Minimize the resulting cardinality lower bound over leaves, adding the number of small primes actually used. Prime powers do not improve coverage. A prime greater than the span has capacity one, so at most the original target count of such primes is ever needed. Reflection preserves all capacities up to relabeling.

To reproduce, use the linked tape data and small-prime recursion. Replace its knapsack at a leaf by:
```js
let hist=new Int32Array(U.length+1);
for(let j=k;j<P.length;j++){
  let p=P[j],n=1;
  if(p<=span){
    let f=Array(p).fill(0);
    for(let t of U) f[t%p]++;
    n=Math.max(0,...A[j].map(r=>f[r]));
  }
  hist[n]++;
}
let n=U.length, more=0;
for(let i=U.length;i>=1&&n>0;i--){
  let take=Math.min(hist[i],Math.ceil(n/i));
  more+=take; n-=i*take;
}
O.min=Math.min(O.min,more+W.filter(x=>x>=0).length);
```
The leaf counts are unchanged: 576,640,960,400. A product of 27 distinct primes is at least 103#, which is 42,988,113,136,439 times the explicit 71# span-200 modulus, rounded down. This essentially reproduces the weighted comparison by counting alone. The [sharp 71-smooth result](https://github.com/eliottcassidy2000/math/blob/d824acd8695c4f20b30edb38511d34f28074c2a8/research/euler-gilbreath-span200-primorial-minimal-at-71.md) forces 20 factors in that smooth class. Thus a globally cheaper span-200 composite fence would have to use 18 or 19 different primes, at least one above 71: 20 distinct primes already cost at least 71#. This does not establish consecutive-prime realism.