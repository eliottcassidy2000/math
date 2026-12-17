# Two erased edge reads: cycles, theta banks, and a sharp composite threshold

In the [modular M3c read model](https://github.com/eliottcassidy2000/math/blob/b0cee90a6294a05b1ba96c06f7fe95173453d969/research/m3c-modular-score-exact-edge-read-and-erasure-law.md) the triangles and divergences are already known. Let n≥3, g=gcd(n,N)>1, and p be the least prime divisor of g. A residual edge-read graph recovers the chart iff it is connected or has precisely two components whose sizes are coprime to g. We price simple, named, distinct edge reads against any two erasures.

- When n is prime, the optimum is **n reads**.
- When n is composite, every bank needs **at least n+1 reads**. For **n=2p** this bound is attained.
- Among connected **bridgeless** banks on composite n, an n+1-read bank exists **iff n=2p**. The restriction to bridgeless banks matters for this last statement; no optimal count for other composite n is asserted.

## Lower bound and the prime case

After two deletions there must still be at least n−2 exact reads, so start with at least n. At n edges, a disconnected successful bank would have two components. Each nontrivial component must have edge connectivity at least three; otherwise two erasures split it and leave at least three total components. At most one component is isolated for n≥3, so such a disconnected bank needs at least 3(n−1)/2>n if n>3.

A connected n-edge bank is unicyclic. With at least two bridges it fails upon erasing both. With no bridges it is an n-cycle. Deleting two cycle edges can isolate a consecutive arc of any size from 1 to n−1. For composite n, choose size p, which fails. With exactly one bridge, a leaf sits on an (n−1)-cycle. Choose an arc of p consecutive vertices of the cycle avoiding its leaf attachment; this is possible since p≤n/2≤n−2. Again two cuts isolate a failed size. For prime n we have g=n; every nontrivial split of the n-cycle has both sizes coprime to g, so n is optimal.

## The theta upper bound and necessity without bridges

Use three internally disjoint paths with the same two ends. If two cuts hit different paths, the third joins the ends and all remaining vertices stay attached. If the cuts hit the same path they isolate only an interior segment. Thus a theta bank succeeds exactly when each path has at most p edges: every isolated size is then <p, so it is coprime to g, whereas p interior vertices can be isolated if a path has ≥p+1 edges. For n=2p, use path lengths (1,p,p), giving n+1 edges without parallel edges.

Conversely a connected bridgeless graph with n+1 edges, after suppressing degree-two vertices, is a theta or two cycles meeting at one vertex. This follows from total excess degree two above degree two: either two vertices have degree three or one has degree four. The alternative to the theta in the first case has a bridge and is excluded. In the two-cycle case each cycle must again have at most p edges, since two cuts can isolate a segment of p interior vertices when its length is larger. Thus n+1≤3p in either case. Since p divides n and composite n>p in this model, this forces n=2p.

These are costs of observing a modular circulation chart, not costs of finding a partition, interpreting a tile graph, or forcing an equal-area port.

## Replay of the theta family
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const p of [2,3,5,7,11,13])for(const g of [...new Set([p,2*p])].filter(x=>x%2||p===2)){
 const n=2*p,E=[[0,1]];let j=2;
 for(let a=0;a<2;a++){
  let last=0;
  for(let k=1;k<p;k++){E.push([last,j]);last=j++;}
  E.push([last,1]);
 }
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
  const P=Array.from({length:n},(_,i)=>i),root=i=>P[i]===i?i:root(P[i]);
  E.forEach(([a,b],k)=>{if(k!==i&&k!==j)P[root(a)]=root(b);});
  const C=new Map();
  for(let i=0;i<n;i++)C.set(root(i),(C.get(root(i))??0)+1);
  if(C.size>2||(C.size===2&&[...C.values()].some(x=>gcd(x,g)>1)))throw Error([p,g,i,j]);
 }
}
```
