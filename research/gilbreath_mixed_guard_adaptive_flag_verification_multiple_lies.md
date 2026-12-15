# Adaptive binary flag verification beyond one lie

In the [combined-height guard envelope](https://github.com/eliottcassidy2000/math/blob/4f36720970f7f42e64c14fcc5892bd718a8d2d5e/research/gilbreath_248_guard_mixed_envelope_exact_three_marks.md), verify the actual passing row against arbitrary failing alternatives. Each query is an XOR of named height-equality flags, and repetition is allowed. The upper bound may read only the three flags at one sufficient certificate. The lower bound uses the full witness cube: on it an arbitrary permitted query, even using other heights, is a known constant plus a linear form in the three edit indicators. Thus the exact problem is adaptive binary linear zero testing in F2³.

Building on the [one-lie adaptive reduction](https://github.com/eliottcassidy2000/math/blob/49da8544808855eea8c65a51a0c6e0a582955fc0/research/ramanujan_gilbreath_widened_hot_guard_adaptive_fault_certificate.md), the exact costs are:

| Wrong replies allowed | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Adaptive | 3 | 5 | 8 | 10 | 14 | 16 | 19 |
| Fixed | 3 | 6 | 10 | 13 | 17 | 20 | 24 |

Each allowed known erasure adds exactly one to the adaptive figure: ignore erased replies for the upper bound, or spend all erasures before any information reaches the tree for the lower bound. The fixed figures are from the linked distance formula with no erasures. In particular, **two lies already defeat the naive extrapolation 3+2e**, even though that expression is sharp for zero and one lie.

## Exact replay

A state is the eight discrepancy counts (one per candidate), truncated at e+1. A candidate remains possible exactly when its count is ≤e. For each nonzero mask and each possible reply, add one to the discrepant candidates. On budget h, a state is winning iff it is already resolved or some query has both children winning on budget h−1. This is precisely the adversarial problem because a sequence admitted by a candidate can actually be produced by an adversary using just that candidate's discrepancy count. Constant masks convey no information and can be skipped.

The full cube supplies the lower bound even if other height labels are permitted in a query: each label either is unchanged across the cube or changes only with its own edit direction. Conversely, on the full envelope an all-zero certificate flag word really does imply passage; this is verification of the actual row, not recovery of every other guard verdict.

```js
function least(n,e,max){
  const N=1<<n, memo=new Map();
  function parity(x){let p=0;while(x){x&=x-1;p^=1;}return p;}
  const A=Array.from({length:N},(_,m)=>
    Array.from({length:N},(_,x)=>parity(m&x)));
  function win(C,h){
    if(C[0]>e||C.slice(1).every(x=>x>e))return true;
    if(h===0)return false;
    const k=h+":"+C.join();if(memo.has(k))return memo.get(k);
    for(let m=1;m<N;m++){
      const next=b=>C.map((v,x)=>Math.min(e+1,v+Number(A[m][x]!==b)));
      if(win(next(0),h-1)&&win(next(1),h-1)){memo.set(k,true);return true;}
    }
    memo.set(k,false);return false;
  }
  for(let h=n;h<=max;h++)if(win(Array(N).fill(0),h))return h;
  return Infinity;
}
const want=[3,5,8,10,14,16,19];
for(let e=0;e<want.length;e++)
  if(least(3,e,want[e])!==want[e])throw Error("depth "+e);
console.log(want);
```

The universal adversary lower bound for n flags is n+2e: answer honestly as the zero candidate for n−1 queries, pick any surviving nonzero vector orthogonal to those queries, then balance discrepancies on every later query where the two candidates would disagree. For the next 2e queries both can remain possible. The table shows the gap between that argument and the exact three-flag decision tree.

## Four flags with no repeated linear form

The [all-fault formula with repeats](https://github.com/eliottcassidy2000/math/blob/a1a75faa01567b2f8b39a9854be30a9264ef47f3/research/gilbreath-248-three-flag-adaptive-all-fault-budgets.md) independently gives the three-flag table above. A different constraint concerns observers that cannot reuse a linear form. Treat freshness on the quotient, not merely freshness of raw labels. The [sharp one-lie result for every rank](https://github.com/eliottcassidy2000/math/blob/8507816b154404c3f5f406762cee0a5297cc5078/research/weil_gilbreath_witness_cube_adaptive_one_lie_zero_test.md) settles the first nontrivial fault count. Here is the exact four-dimensional calculation for the full set of distinct binary linear forms and no erasures:

| Wrong replies allowed | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Fresh adaptive | 4 | 7 | 10 | 13 |
| Fresh fixed | 4 | 7 | 11 | 14 |

Four lies are impossible even adaptively. The full 15-form bank has distance eight, so two truthful transcripts can be reconciled by four lies each. For any smaller adaptive tree, provide that same transcript one queried coordinate at a time. Similarly, in rank three a single lie costs six adaptive fresh reads, but two lies already make the zero test impossible. These statements concern the whole four-dimensional quotient geometry, not a claim that the specific prime guard has a fourth necessary flag.

The adaptive replay adds the set of used masks to the discrepancy state. The fixed replay checks the minimum weight of the nonzero codewords of each subset of the 15 available masks.
```js
function fresh(n,e,limit){
  const N=1<<n, memo=new Map();
  const bit=Array.from({length:N},(_,x)=>x.toString(2).split("1").length%2^1);
  function win(C,used,h){
    if(C[0]>e||C.slice(1).every(x=>x>e))return true;
    if(!h)return false;
    const k=used+":"+h+":"+C.join();if(memo.has(k))return memo.get(k);
    for(let m=1;m<N;m++)if(!(used&(1<<m))){
       const next=b=>C.map((v,x)=>Math.min(e+1,v+Number(bit[m&x]!==b)));
       const U=used|(1<<m);
       if(win(next(0),U,h-1)&&win(next(1),U,h-1)){memo.set(k,true);return true;}
    }
    memo.set(k,false);return false;
  }
  for(let h=n;h<=limit;h++)if(win(Array(N).fill(0),0,h))return h;
  return Infinity;
}
function fourFixed(){
  const p=x=>x?1^p(x&(x-1)):0;
  const b=Array.from({length:16},(_,x)=>p(x)), output=Array(4).fill(16);
  for(let B=1;B<1<<15;B++){
    let d=16;
    for(let x=1;x<16;x++){
      let w=0;for(let m=1;m<16;m++)if((B>>(m-1))&1)w+=b[m&x];
      d=Math.min(d,w);
    }
    for(let e=0;e<4;e++)if(d>2*e)
      output[e]=Math.min(output[e],B.toString(2).split("1").length-1);
  }
  return output;
}
const adaptive=[4,7,10,13];
for(let e=0;e<4;e++)
  if(fresh(4,e,adaptive[e])!==adaptive[e])throw Error("fresh "+e);
if(fourFixed().join()!=="4,7,11,14"||fresh(3,1,6)!==6)throw Error("bank");
```

### Mixed faults with fresh forms

For rank four, a fresh query remains unavailable even if its answer was erased. The following exact mixed budgets still equal the no-erasure adaptive budget plus the indicated number of erasures:
 
| Wrong replies | Known erasures | Adaptive | Fixed |
|---|---:|---:|---:|
| 1 | 1 | 8 | 8 |
| 2 | 1 | 11 | 12 |
| 2 | 2 | 12 | 14 |
| 3 | 1 | 14 | 15 |

Three lies with two erasures are impossible: on the full menu two inputs differ at just eight positions, and the adversary can erase two and split the other six disagreements. When there are no lies in any rank n, n+s adaptive fresh reads suffice and are necessary for s<2^(n−1): query a form not yet used and outside the span of reliable replies. Even at rank n−1 there are 2^(n−1) forms outside that span, so fewer than that many erasures cannot exhaust them. At or above that threshold, one nonzero input can be hidden completely.

For the adaptive lower bounds in the table, an adversary may exhaust the erasure budget first. Any subsequent tree is a no-erasure fresh tree on a subset of the full menu and cannot beat the corresponding unrestricted-menu optimum. For the upper bounds branch on a third possible answer, “erased”, and remove the queried form in that branch as well.

The solver uses one safe pruning rule. For each surviving nonzero vector, count unused forms that separate it from zero. If the smaller of this count and the remaining query budget is at most the total remaining lie budgets of the two candidates plus the erasure budget, the adversary can still keep the two transcripts identical: erase or assign each differing answer to one candidate's unused budget. This makes the mixed search small without changing its result. The fixed costs use the same subset enumeration above with target distance 2e+s+1.
```js
function freshFault(n,e,s,limit) {
 const N=1<<n, memo=new Map();
 const p=x=>x?1^p(x&(x-1)):0,A=Array.from({length:N},(_,m)=>Array.from({length:N},(_,x)=>p(m&x)));
 const active=Array.from({length:N},(_,x)=>A.reduce((u,a,m)=>u|(a[x]?1<<m:0),0));
 const bits=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
 function win(C,used,d,r){
  if(C[0]>e||C.slice(1).every(x=>x>e))return true;
  if(!d||C.some((v,x)=>x&&v<=e&&Math.min(d,bits(active[x]&~used))<=2*e-C[0]-v+r))return false;
  const key=[used,d,r,...C].join(); if(memo.has(key))return memo.get(key);
  for(let m=1;m<N;m++)if(!(used&(1<<m))){
   const B=used|(1<<m), next=b=>C.map((v,x)=>Math.min(e+1,v+Number(A[m][x]!==b)));
   if((!r||win(C,B,d-1,r-1))&&win(next(0),B,d-1,r)&&win(next(1),B,d-1,r)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 return [win(Array(N).fill(0),0,limit,s),memo.size];
}
for(const [e,s,t] of [[1,1,8],[2,1,11],[2,2,12],[3,1,14]]){
  if(!freshFault(4,e,s,t)[0]) throw Error("failed upper bound "+[e,s,t]);
}
if(freshFault(4,3,2,15)[0])throw Error("full-menu obstruction");
```
