# Exact offset–factor–read tradeoff for the 17 shortened-core survivors

The [six-offset certificate](https://github.com/eliottcassidy2000/math/blob/084c4788ee5a08e6607962127bf19f3c8623c5d3/research/gilbreath-six-early-required-offsets-sharp-survivor-bank.md) fixes 17 actual start/core records. Treat a read at a named offset as successful only if that offset is required and exposes a divisor at most the factor cap. Stop on a successful read. A read that cannot reject the record is counted as one miss (whether it was a nonrequired offset or an eligible offset without a small factor); the Miss answer does not further distinguish these cases. We address the same fixed bank for all records; this is not a claim about all starts.

The exact Pareto triples (maximum offset, factor cap, number of reads) are

    480, 7351, 7
    480, 8419, 6
    510, 2791, 11
    510, 2801, 10
    510, 3697, 9
    510, 3823, 8
    510, 3877, 7
    516, 2791, 10
    516, 2801, 9
    726, 2803, 8
    726, 7867, 6
    756, 2371, 11

Thus at the earliest possible endpoint, 480, a factor cap of 7351 is enough only with **seven** reads; six need a cap of 8419. If one instead minimizes the factor cap all the way to 2371, the earliest endpoint is 756 and needs eleven reads. This prices three resources on the same survivor list.

With factor cap 10000 the optimal aggregate rejection time for the 17 equally weighted records is **44 reads total** (mean 44/17), attained by the six-read schedule (2,30,336,510,726,480). If the endpoint is restricted to 480 the sharp total is **46**, attained by (0,212,372,86,164,480). Here “total” sums each record's stopping index, not the number of different tests in the schedule. A binary stop-or-continue decision tree offers no extra freedom outside this schedule model: once a read succeeds that branch terminates; only the all-miss branch continues.

## Exact recurrence and replay

For each offset h and cap p, let its mask denote exactly the records it rejects. To minimize number of reads a state S of still-surviving records changes to S minus that mask. Branching on any one member of S is enough for the cardinality recurrence: some chosen mask must hit that member, and set-cover order does not affect validity. For the aggregate time recurrence, every useful next mask is allowed and each move costs |S|. A choice on the target endpoint and factor cap can change only at a witnessed eligibility threshold. Enumerate these thresholds and keep only undominated triples.

Run after computing the array A in the linked six-offset certificate:

```js
const H=[...new Set(A.flatMap(a=>a.map(v=>v[0])))].sort((a,b)=>a-b);
const P=[...new Set(A.flatMap(a=>a.map(v=>v[1])))].sort((a,b)=>a-b);
const N=(1<<A.length)-1, cache=new Map;
const bitCount=x=>x.toString(2).replace(/0/g,"").length;
const mask=(h,p)=>A.reduce((s,a,i)=>s|(a.some(([u,q])=>h===u&&q<=p)?1<<i:0),0);
function family(h,p){return H.filter(u=>u<=h).map(u=>[u,mask(u,p)]).filter(r=>r[1]);}
function minCard(M){
  const key=M.join(",");if(cache.has(key))return cache.get(key);
  const by=Array.from({length:A.length},(_,i)=>M.filter(x=>x>>i&1)),memo=new Map([[0,0]]);
  function F(S){
    if(memo.has(S))return memo.get(S);
    let cand=null;
    for(let i=0;i<by.length;i++)if((S>>i&1)&&(!cand||by[i].length<cand.length))cand=by[i];
    let ans=Infinity;for(let x of cand)ans=Math.min(ans,1+F(S&~x));
    memo.set(S,ans);return ans;
  }
  const r=F(N);cache.set(key,r);return r;
}
const feasible=[];
for(const h of H)for(const p of P){
  let M=[...new Set(family(h,p).map(x=>x[1]))];
  if(M.reduce((s,x)=>s|x,0)!==N)continue;
  M=M.filter(x=>!M.some(y=>x!==y&&(x&y)===x)).sort((a,b)=>a-b);
  feasible.push([h,p,minCard(M)]);
}
const frontier=feasible.filter(x=>!feasible.some(y=>y.every((a,i)=>a<=x[i])&&y.some((a,i)=>a<x[i])));
if(JSON.stringify(frontier)!==JSON.stringify([[480,7351,7],[480,8419,6],[510,2791,11],[510,2801,10],[510,3697,9],[510,3823,8],[510,3877,7],[516,2791,10],[516,2801,9],[726,2803,8],[726,7867,6],[756,2371,11]]))throw Error("frontier");
function total(h,p){
  const M=family(h,p),memo=new Map([[0,0]]);
  function F(S){
    if(memo.has(S))return memo.get(S);
    let r=Infinity;for(const [_,m] of M)if(S&m)r=Math.min(r,bitCount(S)+F(S&~m));
    memo.set(S,r);return r;
  }
  return F(N);
}
if(total(480,10000)!==46||total(10000,10000)!==44)throw Error("stop time");
function score(order,p){
  let S=N,cost=0;for(const x of order){cost+=bitCount(S);S&=~mask(x,p);}if(S)throw Error("uncovered");return cost;
}
if(score([0,212,372,86,164,480],10000)!==46||score([2,30,336,510,726,480],10000)!==44)throw Error("schedule");
```

Transfer templates: [no-reread Sudoku policy](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) suggests tracking the whole surviving set, [Schläfli reserve](https://github.com/eliottcassidy2000/math/blob/b22348a81224148955dcaf12e535776fbb1dbbd2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) separates the capacity of a named row from availability in the same board, and [the tilted Collatz budget](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) distinguishes a first-hit price from mere eventual exclusion.
