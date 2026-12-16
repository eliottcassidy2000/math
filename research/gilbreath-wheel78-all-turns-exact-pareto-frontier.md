# The 78-gap wheel frontier is exact through every number of turns

The [one-turn census](https://github.com/eliottcassidy2000/math/blob/bee78f684c2f901f9f4372eb268f578345fc9118/research/gilbreath-wheel78-marked-one-turn-exact-gap-price-frontier.md) uses an initial gap 4 and marked first gap 6. With raw gaps 6,12,78, normalize steps to 1,2,13 on the unit residues modulo M=5005 after that initial mark. Longer returns can cross the start residue without landing on it, so repeating a one-turn result is not a lower bound by itself.

For **every** positive number T of turns, the exact nondominated counts at marked phase 1 are
$
314T\le k\le352T,\qquad l=\max(2730T-6k,3046T-7k).
$
Here k is the number of gaps 78, and l is the total gap count. The same lower bounds hold for cycles starting at any phase without the first-gap mark. In particular a shortest T-turn cycle has l=618T and necessarily k=352T, even if it skips every intermediate visit to its initial phase.

## Potential certificate, not a search up to a finite turn count

For each row (A,B,C) in the following table put integer weight M(A+B e)−Cs on an arc of normalized length s, where e is 1 for a long gap and 0 otherwise.

| A | B | C | Lower bound on a T-turn cycle |
|---:|---:|---:|---|
| 0 | 1 | 314 | k≥314T |
| 1 | 0 | 618 | l≥618T |
| 1 | 6 | 2730 | l+6k≥2730T |
| 1 | 7 | 3046 | l+7k≥3046T |
| 1 | −1 | 266 | l−k≥266T |

For each row, two sweeps of edge relaxation from zero produce a potential H with H(v)−H(u) no larger than the arc weight on **every** retained edge. The replay explicitly verifies the inequalities on all edges; no stopping heuristic is used as evidence. A closed walk telescopes the potential, removing its dependence on the number of turns. Its sum of arc lengths is MT, so the table follows, and the last row excludes k>352T even in a fastest tie.

For the upper frontier, take marked one-turn witnesses at phase 1, independently checked by an exact resource-count recurrence below. For each T and integer k in [314T,316T], distribute k among T one-turn counts in [314,316]; for k in [316T,352T], use counts in [316,352]. Every integer sum in either interval is possible. Concatenate at phase 1: the corresponding supporting inequality stays an equality because all chosen one-turn points lie on its same linear segment. This proves the full multi-turn tradeoff and not just the limiting mean.

```js

const M=5005,D=[1,2,13];
const ok=x=>[5,7,11,13].every(p=>x%p!==0);
const edge=[];for(let u=0;u<M;u++)if(ok(u))for(let s of D){
 const v=(u+s)%M;if(ok(v))edge.push([u,v,s,+(s===13)]);
}
for(const [A,B,C] of [[0,1,314],[1,0,618],[1,6,2730],[1,7,3046],[1,-1,266]]){
 const H=new Int32Array(M),cost=(s,e)=>M*(A+B*e)-C*s;
 for(let pass=0;pass<2;pass++)for(const [u,v,s,e] of edge)
  H[v]=Math.min(H[v],H[u]+cost(s,e));
 for(const [u,v,s,e] of edge)
  if(H[v]>H[u]+cost(s,e))throw Error("not a potential");
}
const W=353,INF=65535,dp=new Uint16Array((M+1)*W).fill(INF);
if(!ok(1)||!ok(2)||!ok(3337))throw Error("first mark");
dp[W]=1;
for(let z=1;z<M;z++)if(ok((1+z)%M))for(let s of D)if(z+s<=M&&ok((1+z+s)%M)){
 const e=+(s===13);
 for(let k=0;k+e<W;k++){
  const u=dp[z*W+k],v=(z+s)*W+k+e;
  if(u!==INF&&u+1<dp[v])dp[v]=u+1;
 }
}
for(let k=314;k<=352;k++)if(dp[M*W+k]!==Math.max(2730-6*k,3046-7*k))throw Error(k);

```

The phase graph acts on prime-wheel residues only. Nothing here asserts that the words are realized by consecutive primes or that these shortest words preserve an odd wall trace.
