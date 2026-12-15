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
