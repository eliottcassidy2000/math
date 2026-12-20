# One wrong bit plus one erasure: exactly seven adaptive distinct intervals

In the two-million-gap final-prefix wheel, with the same ten base tests and no raw reads, the exact centered budget for **one silently wrong interval bit and one announced erasure** is **seven adaptive attempts**, with no repeated intervals. This is between [six with rereads](https://github.com/eliottcassidy2000/math/blob/5a73d0fa2b8f6f511f4583960aee5822bc60ea20/research/littlewood-gilbreath-two-million-adaptive-any-interval-faults.md) and [nine fixed distinct checks](https://github.com/eliottcassidy2000/math/blob/cedc9fe5852cf9a27e8a8a401c8e5893c6eccba8/research/shannon-gilbreath-distinct-interval-mixed-fault-sharp-triangle-core.md). Demand acceptance on the true tape under those faults and rejection of all tapes with a wrong row 161. Other correct-row tapes need not be accepted.

## Finite reduction, including arbitrary cuts in the lower bound

Use the [17 exceptional cells and 555 full bad cylinders](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md). The three relevant independent wheel blocks are [1094423,1094425), [1319932,1319936), and [1319942,1319947); their lexicographically sorted gap-word options have counts 2,4,8. Projecting bad cylinders to the three blocks gives 52 bad triples. Fixing **every other block to the actual options** also gives the same 52 triples: for each triple, at least one bad cylinder survives that fixing. This last test makes the lower bound global over all possible interval cuts. It can be reproduced by discarding bad cylinders that specify an alternative nonzero-displacement word in a block other than these three, then projecting as before. Both projections give the predicate in the code.

On these 52 explicit witness tapes, every cut outside the listed block interiors has displacement zero. Give the lower-bound algorithm unlimited distinct neutral cuts: two physical intervals with endpoints in the interiors are still distinct only when the cut pair differs, while one neutral endpoint may give multiple probes with the same response. This grants more probes than required for a lower bound. For the upper bound, use only the seven explicitly named cuts and count each of their physical intervals once. The two tests thus use the same 52 projected states but bound in opposite directions; no collapse of physical rereads is used for the upper construction.

## Exact search

Maintain two bitsets for bad states that have spent zero or one wrong answer. The actual tape always has honest answer “match”; remember whether its own possible lie has been spent. An erasure consumes the shared erasure allowance without removing candidates. If the actual tape becomes impossible, reject; if all bad states become impossible, certify. Otherwise search all unused instruments and require all possible branches to finish. The search prunes a query with constant “match” on all remaining bad states: the adversary could truthfully answer match and leave an unchanged problem with fewer resources. A resource bound prunes when only erasure slots remain or when a zero-lie bad state has fewer than two nonerased reports left.

```js
const rows=[
 [0,-1,[0]],
 [1094424,0,[0,-1]],
 [1319933,1,[0,-1,-1,-1]],
 [1319934,1,[0,-1,-1,0]],
 [1319935,1,[0,-1,0,0]],
 [1319943,2,[0,0,0,1,1,1,1,1]],
 [1319944,2,[0,0,0,1,1,0,0,0]],
 [1319945,2,[0,1,1,1,1,0,1,1]],
 [1319946,2,[0,1,0,1,0,0,1,0]]
];
const P=[];
for(let a=0;a<2;a++)for(let b=0;b<4;b++)for(let c=0;c<8;c++)
 if(a===1||b===1||((b===0||b===2)&&c>=2))P.push([a,b,c]);
if(P.length!==52)throw Error("projection");
const full=(1n<<52n)-1n;
function prove(lower,depth){
 const R=lower?rows:rows.filter(z=>z[0]!==1319944&&z[0]!==1319946);
 const Q=new Map;
 for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){
  let m=0n;for(let k=0;k<P.length;k++){
   let shift=w=>R[w][2][R[w][1]<0?0:P[k][R[w][1]]];
   if((shift(i)-shift(j))%3)m|=1n<<BigInt(k);
  }
  if(m){let q=Q.get(m)??{m,cap:0,physical:[]};
   q.physical.push([R[i][0],R[j][0]]);
   q.cap=lower&&i===0?8:Math.min(8,q.cap+1);Q.set(m,q);
  }
 }
 const T=[...Q.values()], pow=T.map((_,i)=>1n<<BigInt(4*i));
 let start=0n;for(let i=0;i<T.length;i++)start+=BigInt(T[i].cap)*pow[i];
 const seen=new Set;let calls=0;
 function f(b0,b1,a,e,U,t){
  if(!(b0|b1))return true;
  if(t<=e || b0&&t-e<2)return false;
  const key=[b0,b1,a,e,U,t].join();if(seen.has(key))return false;
  calls++;
  for(let i=0;i<T.length;i++)if(U/pow[i]%16n){
   const m=T[i].m, z=full^m,W=U-pow[i];
   if(!(m&(b0|b1)))continue;
   if(!f(b0&z,(b1&z)|(b0&m),a,e,W,t-1))continue;
   if(a&&!f(b0&m,(b1&m)|(b0&z),0,e,W,t-1))continue;
   if(e&&!f(b0,b1,a,e-1,W,t-1))continue;
   return true;
  }
  seen.add(key);return false;
 }
 return [f(full,0n,1,1,start,depth),calls];
}
const lower=prove(true,6),upper=prove(false,7);
if(lower[0]||!upper[0])throw Error(JSON.stringify([lower,upper]));
console.log({lower,upper});
```

For an executable strategy, replace a successful nonterminal return with the successful instrument and its three recursively returned branches. If several distinct intervals have identical response behavior, take any unused member of that type. In the upper bank the capacities are precisely the physical multiplicities. This proves the mixed-fault budget for yes/no congruence checks, not for richer reports returning the complete integer interval sum.

## Even full integer sum reports cannot reduce seven to six

The lower bound extends to **exact interval sums**, rather than just match bits. Subtract the reference sum from the received sum. On the 52 selected bad tapes a truthful difference on cut pair i,j is twice the difference of the table offsets: a cut displacement of four in prime position moves the cumulative half-gap sum by two. The factor two is irrelevant to distinguishing possible values. Group each probe by its truthful-response partition of the 52 states, remembering the class whose response is the actual tape's answer. Nonzero labels may be relabeled within a probe; do not merge their classes. Add an extra empty class for a false integer answer outside all the truthful values. The exact-sum branching then still excludes six attempts, visiting 30,437 distinct nonterminal search states in the replay below. Seven remains sufficient because an exact sum can be turned into its mod-3 match bit, without increasing the number of corrupted reports.

Using the arrays rows, P and full defined above, the stronger lower-bound replay is:

```js
const Q=new Map;
for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
 let masks=new Map;
 for(let k=0;k<P.length;k++){
  const shift=w=>rows[w][2][rows[w][1]<0?0:P[k][rows[w][1]]];
  const z=shift(j)-shift(i);masks.set(z,(masks.get(z)??0n)|(1n<<BigInt(k)));
 }
 const y=masks.get(0)??0n;if(y===full)continue;
 const others=[...masks].filter(([z])=>z!==0).map(([,m])=>m)
  .sort((a,b)=>a<b?-1:a>b?1:0);
 const key=[y,...others].join(),q=Q.get(key)??{y,others:[...others,0n],cap:0};
 q.cap=i===0?8:Math.min(8,q.cap+1);Q.set(key,q);
}
const T=[...Q.values()],pow=T.map((_,i)=>1n<<BigInt(4*i));
const U=T.reduce((u,q,i)=>u+BigInt(q.cap)*pow[i],0n);
const seen=new Set;let calls=0;
function exact(b0,b1,a,e,u,t){
 if(!(b0|b1))return true;
 if(t<=e||b0&&t-e<2)return false;
 const key=[b0,b1,a,e,u,t].join();if(seen.has(key))return false;
 calls++;
 for(let i=0;i<T.length;i++)if(u/pow[i]%16n){
  const {y,others}=T[i],v=u-pow[i];
  if(!((b0|b1)&(full^y)))continue;
  if(!exact(b0&y,(b1&y)|(b0&(full^y)),a,e,v,t-1))continue;
  if(a&&!others.every(m=>exact(b0&m,(b1&m)|(b0&(full^m)),0,e,v,t-1)))continue;
  if(e&&!exact(b0,b1,a,e-1,v,t-1))continue;
  return true;
 }
 seen.add(key);return false;
}
if(exact(full,0n,1,1,U,6)||calls!==30437)throw Error(calls);
```
