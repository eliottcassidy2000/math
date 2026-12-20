# The 47-wheel integer seed with one erased exact report

Using [the pinned 54-state integer reduction](https://github.com/eliottcassidy2000/math/blob/f8f3c1066bbe2337204cf8c2d4a10cd76f02eba9/research/nemenyi-gilbreath-row110-exact-wheel-query-frontier.md), one announced erasure, with no coordinate reread, changes the sharp minimax physical read budgets from **5 adaptive / 6 fixed** to **7 adaptive / 11 fixed**. For certification of the actual seed, not minimax identification, the sharp budgets are **5 adaptive / 8 fixed**, up from four each. Only the 11 raw coordinates of the four live sections are relevant: the supplied legal path variables are independent across sections, so all other raw coordinates can be fixed identically for every input in the hard family.

The [four disjoint supports on the actual tape](https://github.com/eliottcassidy2000/math/blob/47b46cb76da276cdd251b0cf62e11d426f387f78/research/nemenyi-gilbreath-row110-exact-four-pair-omission-matching.md) each require one known read. A fixed bank must include both members of each pair to survive an erasure. Adaptively query one per pair and take the other only where erased, costing at most five. An adversary can erase the first useful query, leaving four successful queries necessary.

For the minimax task, a fixed bank needs two differing coordinates for every pair of compatible inputs with unequal output. Enumerating all 2048 banks leaves the full 11-coordinate bank alone. For adaptive reads, the subproblem is the surviving set of inputs, the as-yet unread coordinates, and the remaining erasure count. A nonconstant output requires a query. On a known reply restrict to the corresponding input subset; on an erased reply remove the query without restricting the inputs. Minimize the maximum successor value plus one. A constant probe cannot improve that value: it can be skipped without reducing what is known or spending the erasure budget. There are no probabilistic assumptions. In particular the unread mask cannot be dropped from the state after an erasure.

```js
const R=[];
for(const i of [0,1,2])for(const j of [0,1,2])for(const k of [0,1,2])for(const l of [0,1]){
 const b=[4,2,1][i]+8*[4,2,1][j]+64*[6,5,3][k]+512*[2,1][l];
 const y=["ABC","BBB","BBD"][i][j]+"ABB"[k]+"AB"[l];
 R.push({b,y});
}
const ALL=2047,memo=new Map();
function opt(R,un,E) {
 if(R.every(x=>x.y===R[0].y))return 0;
 const key=[E,un,...R.map(x=>x.b)].join();
 if(memo.has(key))return memo.get(key);
 let cost=99;
 for(let i=0;i<11;i++)if(un>>i&1){
  const a=R.filter(x=>x.b>>i&1),b=R.filter(x=>!(x.b>>i&1));
  if(!a.length||!b.length)continue;
  const u=un^(1<<i);
  cost=Math.min(cost,1+Math.max(opt(a,u,E),opt(b,u,E),E?opt(R,u,0):0));
 }
 memo.set(key,cost);return cost;
}
const two=m=>!!(m&(m-1));
const fixed=[];
for(let m=0;m<=ALL;m++)
 if(R.every((x,i)=>R.slice(i+1).every(y=>x.y===y.y||two(m&(x.b^y.b)))))fixed.push(m);
if(R.length!==54||opt(R,ALL,1)!==7||opt(R,ALL,0)!==5||fixed.join()!==String(ALL))throw Error("frontier");
```

This extends the measurement result for a finite integer seed, not prime adjacency or infinite renewal. It assumes exactly the supplied bands and wheel tests; erased arithmetic tests, silent wrong reports, and rereads are different models.
