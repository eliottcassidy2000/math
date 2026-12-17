# Two erasures and a seven-read one-lie tree on the 69 survivors

Use the 69 masks and all-zero target from the [adaptive audit](https://github.com/eliottcassidy2000/math/blob/01db8a8952e468c94825eb718da4f93bde8f9a18/research/gilbreath-sixty-nine-survivors-exact-adaptive-early-audit.md). Addresses are physical, with no rereads. These are finite audit statements.

**One wrong bit:** seven feedback reads suffice by offset **540**. Six reads are impossible even with all 68 addresses, and seven are impossible below offset 540; the result is sharp in both coordinates. In the same tree notation as the prior proof (side branch after the first positive; reject at a second positive), the verified tree is:

```js
const T=[[2,[0,6,152,216,66,510]],[6,[14,30,540,74,216]],[212,[0,516,216,74]],[14,[0,30,216]],[30,[0,152]],[216,[510]]];
for(const row of [[],...A])if(check(row,T,"lie",!row.length)>7)throw Error("depth");
```

**Two erased bits:** exactly six feedback reads are necessary and sufficient, with sharp endpoint **510** at that depth. The adversary can erase the first two queries, after which the four-read clean lower bound still applies (no useful answer was obtained). For the endpoint result the exact two-erasure recursion below returns no tree at 509 and a tree at 510. A node is `[offset, zero branch, erasure branch]`; a positive report rejects immediately. The state is the surviving subset of actual rows, unused addresses, and the read/erasure quotas. Clean branches can search unordered covers because every nonterminal report is then zero, so choosing an uncovered row and branching on its available hits loses no strategy. Prior to spending the erasures all possible useful first queries must be included.

```js
function erase(A,cap,b,e){
 const V=[...new Set(A.flat())].filter(x=>x<=cap).sort((a,b)=>a-b);
 const M=V.map(d=>A.reduce((m,r,i)=>r.includes(d)?m|1n<<BigInt(i):m,0n));
 const full=(1n<<BigInt(A.length))-1n, dead=new Set;
 function go(z,W,b,e){
  if(!z)return [];if(b<=e)return null;
  const key=[z,W,b,e].join();if(dead.has(key))return null;
  const I=V.map((_,i)=>i).filter(i=>W>>BigInt(i)&1n);
  let pick=null;
  for(let i=0;i<A.length;i++)if(z>>BigInt(i)&1n){
   const opts=I.filter(j=>M[j]>>BigInt(i)&1n);if(opts.length<=e){dead.add(key);return null;}
   if(!pick||opts.length<pick.length)pick=opts;
  }
  for(const j of (e?I:pick)){
   if(!(M[j]&z))continue;
   const w=W^(1n<<BigInt(j));
   const a=go(z&~M[j],w,b-1,e);if(!a)continue;
   const x=e?go(z,w,b-1,e-1):[];if(x)return [V[j],a,x];
  }
  dead.add(key);return null;
 }
 return go(full,(1n<<BigInt(V.length))-1n,b,e);
}
if(erase(A,509,6,2)!==null||!erase(A,510,6,2))throw Error("two erasures");
```

## Exact one-lie lower bounds

Use the previous linked `adaptive` replay with the following optional clean-branch pruning: whenever a currently available address covers a subset of the rows covered by another available address, the subset query need not be picked first in a side-cover search. Among identical coverage masks prefer the earlier index. This is safe **only in the unordered side-cover subproblem**: if the superset is already used by a candidate cover, choose it first; otherwise substitute it for the subset. All demand counts there are lower bounds on the number of hits, so the substitution cannot hurt even for demand two. Do not use this pruning on the all-zero spine.

For a direct replay, after constructing `mask` and before defining `covers`, add:
```js
const D=mask.map((v,i)=>mask.flatMap((u,j)=>
 i!==j&&(v&u)===v&&(u!==v||j<i)?[j]:[]));
```
Then, only after the line `for(const j of pick){` of `covers`, add:
```js
if(D[j].some(i=>available.includes(i)))continue;
```
Finally test:
```js
if(adaptive(A,539,7,"lie")!==null||adaptive(A,Infinity,6,"lie")!==null)
 throw Error("one-lie lower bound");
```
