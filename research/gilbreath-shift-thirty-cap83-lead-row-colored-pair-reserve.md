# Shift-30 cap-83 lead row: exact one- and two-prime reserve

The [weighted cap-83 search](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) separates exceptional primes from the count-only tail. Here is a different compression for the exceptional primes: to maximize clearance, retain disjoint pairs carrying their prime labels, then finish by bipartite matching. Unlike the [Poisson-binomial law for the clean tail](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md), this computes feasibility, not probability.

## Exact reduction

Group interior sites by their residues at each remaining prime, excluding residues hit by an endpoint. One phase per prime selects at most one group. When each group has size at most two, form a graph of legal pairs colored by prime. For every vertex-disjoint family D of pairs using distinct prime colors, discard its vertices and primes. In the residual bipartite graph, join a site to a prime if its phase is legal (even when its original group contained two sites). Write ν for maximum matching size there.

Maximum clearance equals **max_D (2|D| + ν)**. In any physical cover, assign each cleared site to exactly one prime witnessing it. Primes assigned two produce disjoint differently colored pairs, and primes assigned one give the residual matching. Conversely the pairs and matching select compatible legal phases by CRT. Collateral coverage cannot hurt. The same argument works after deleting any specified primes. This is *announced* deletion before choosing phases, not a fixed assignment robust to later loss. For larger groups choose disjoint labeled subsets of size ≥2 (not necessarily whole groups) before running the residual matching.

Compare the archived [CRT parabola rectangle calculation](https://github.com/eliottcassidy2000/math/blob/acf29f75016416d7970fc1a42ac2f473a610b7e7/05-knowledge/results/erdos50_40_overnight_20261208/CRT-PARABOLA-BARRIER.md): coordinate collisions, not just counts, determine whether independent witnesses can be assigned. Here the retained object is a prime-colored pair graph and its legal fallback incidences.

## Cutoffs on the fixed row

Use the cap-83 class n = 69797929287393764063439298823113 modulo 267064515689275851355624017992790, and candidate integers n+2x. The 11 endpoint offsets are listed in the replay. That leaves 39 unresolved sites and all legal groups through 239 have size at most two.

| Cap | Secondary primes | Maximum cleared, no loss | Failing single losses | Failing unordered pairs of losses |
|---:|---:|---:|---:|---:|
|211|24|38|24|276|
|223|25|39|25|300|
|227|26|39|12|325|
|229|27|39|0|249|
|233|28|39|0|23|
|239|29|39|0|0|

Thus the respective first cutoffs are **223, 229, 239**. Removing 89 and 101 at cap 233 leaves at most 38 clearable. Robustness is monotone in cap: ignore the new prime, whether or not it was lost. The number of failing pairs need not be monotone because more pairs are tested at larger caps.

The integer N below witnesses a full cover at cap 223: all its prescribed interior sites have a divisor at most 223 (the other interior positions are even), and all endpoints are coprime to the wheel through 223. Endpoint primality is not asserted. This does not optimize over other cap-83 rows or prove Gilbreath.

## Executable exact replay (Node.js)

```js
const E=[0,30,62,99,137,167,215,245,275,305,335];
const n=69797929287393764063439298823113n,w=267064515689275851355624017992790n;
const P=Array.from({length:238},(_,i)=>i+2).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;
 return true;
});
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&
 P.filter(p=>p<=83).every(p=>(n+2n*BigInt(x))%BigInt(p)!==0n));
const Q=P.filter(p=>p>83).map(p=>{
 const g={};
 for(const x of R)if(!E.some(e=>(x-e)%p===0))(g[x%p]??=[]).push(x);
 return [p,Object.values(g)];
});
function check(b){if(!b)throw Error("certificate mismatch")}
check(R.length===39&&Q.every(([p,g])=>g.every(a=>a.length<=2)));
function analyze(Q,R,cap,omit=0){
const q=Q.filter(([p])=>p<=cap&&p!==omit), m=new Map(R.map((x,i)=>[x,1n<<BigInt(i)]));
const dd=q.map(([p,g])=>[p,g.filter(a=>a.length===2).map(a=>[a,m.get(a[0])|m.get(a[1])])]).filter(([p,g])=>g.length).sort((a,b)=>a[1].length-b[1].length);
let calls=0,best=-1,answer=[], ceiling=R.length;
function score(mask,w){
 const avail=q.filter(([p])=>!w.some(([r])=>r===p));
 const hit={};
 function aug(x,S){for(const [p,g] of avail)if(!S.has(p)&&g.some(a=>a.includes(x))){S.add(p);if(!hit[p]||aug(hit[p],S)){hit[p]=x;return true}}return false}
 let n=2*w.length;for(const x of R)if(!(m.get(x)&mask)&&aug(x,new Set()))n++;
 if(n>best){best=n;answer=w.concat(Object.entries(hit).map(([p,x])=>[+p,[x]]))}
}
function dfs(i,M,w){calls++;if(best>=ceiling||q.length+w.length+dd.length-i<=best)return;
 if(i===dd.length){score(M,w);return}
 const [p,g]=dd[i];for(const [a,b] of g)if(!(b&M))dfs(i+1,M|b,[...w,[p,a]]);dfs(i+1,M,w)
}dfs(0,0n,[]);return {best,calls,answer}
}
const rows=[[211,24,38,24,276],[223,25,39,25,300],[227,26,39,12,325],
 [229,27,39,0,249],[233,28,39,0,23],[239,29,39,0,0]];
for(const [cap,k,b,l1,l2] of rows){
 const ps=Q.filter(([p])=>p<=cap).map(([p])=>p);
 const one=ps.filter(p=>analyze(Q,R,cap,p).best<39);
 let two=0;
 for(let i=0;i<ps.length;i++)for(let j=i+1;j<ps.length;j++)
  if(analyze(Q.filter(([p])=>p!==ps[j]),R,cap,ps[i]).best<39)two++;
 check(ps.length===k&&analyze(Q,R,cap).best===b&&one.length===l1&&two===l2);
 if(cap===227)check(one.join()==="89,97,101,103,107,113,127,137,139,149,163,191");
}
check(analyze(Q.filter(([p])=>p!==101),R,233,89).best===38);
const N=312412810457808011199813067427918116732931619777472075278451704062253484902893497417513n;
const A=P.filter(p=>p<=223).map(BigInt);
check((N-n)%w===0n&&E.every(x=>A.every(p=>(N+2n*BigInt(x))%p!==0n)));
check(R.every(x=>A.some(p=>(N+2n*BigInt(x))%p===0n)));
console.log("verified");
```
