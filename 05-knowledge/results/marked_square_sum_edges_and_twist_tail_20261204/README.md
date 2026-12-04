# Marked square-sum edges and a growing twist-height cutoff

Extends [the Euler-product versus exact edge work](../euler_three_triangle_channels_20261204/README.md), [Gerbicz reconstruction](../session124_gerbicz_reconstruction_20261031/GERBICZ_RECONSTRUCTION.md), and [feeder root numbers](../feeder_twist_signs_and_eight_tilings_20261204/README.md).

## Complete path support

In any Hamiltonian graph every edge is on a spanning path and every edge can be omitted by a spanning path. For an edge of a chosen oriented Hamiltonian cycle, delete another cycle edge to keep it, or delete it to omit. For a chord \(uv\), delete the two edges leaving \(u,v\) in the oriented cycle. The two resulting components have endpoints \(u,v\) on different components. Add \(uv\) to join them. Deleting the incoming pair instead gives a second route. To omit a chord, simply open the cycle.

By Gerbicz, this applies to **every** square-sum graph \(Q_n\) from 32 onward. Thus the complete path support at every order above the threshold is exactly the graph edge set, with no unused or mandatory path edges. This does not imply cycle support. An exact cycle-use count for an edge \(uv\) is the count of Hamiltonian paths from \(u\) to \(v\) in \(Q_n-uv\), oriented from the specified u. For a single 2-opt insertion into a given cycle, let x,y be the successors of u,v under one common orientation. The chord can be inserted with that cut precisely if x+y is a square. Equivalently \(r^2+s^2=N^2+t^2\) for \(r^2=u+x,s^2=v+y,N^2=u+v,t^2=x+y\). This is the arithmetic four-edge witness; absence for one cycle does not exclude all cycles.

Below 32 the nontrivial orders admitting paths and their entire unused sets (computed by exhaustive enumeration, reversal paired) are:
- 15,16,17: 1–3 only.
- 23: 4–5, 3–6, 3–13, 1–15.
- 25: 1–15 only; 26: 1–3 only; 27: none.
- 28: 7–9 only; 29 and 30: 2–7, 7–9, 5–20; 31: 7–9 only.
- Other orders 2–31: no Hamiltonian path. Order 1 has the empty path, no edges.

Cycles, exact support census:
| n | distinct cycles | graph edges | unused |
|---:|---:|---:|:---|
|32|1|46|14, namely 1–3,1–24,2–7,3–22,4–5,4–12,5–20,6–10,6–19,7–9,8–17,11–14,13–23,15–21|
|33|1|49|16, namely 1–3,1–24,2–7,3–22,3–33,4–5,4–12,5–31,6–10,6–19,7–9,8–17,11–14,13–23,15–21,16–20|
|34|11|52|2–7,5–31,7–9|
|35|57|55|none|
|36|31|57|6–30|
|37|20|59|none|
|38|25|61|5–11,11–14|
|39|50|63|none|
|40|64|65|none|
|41|464|68|none|
|42|1062|71|none|
|43|4337|74|none|
|44|10091|77|none|

The regressions 35→36 and 37→38 show that all-edge cycle support is not monotone. Census replay fixes the starting vertex, pairs reversal, and prunes only on necessary residual degrees. Small path replay is the ordinary DFS from each endpoint with smaller-endpoint orientation; its raw output is below.

## The Lemoine edge, at its own height

Given odd \(N=p+2q\) with distinct primes, the marked edge is \(\{8pq,(p-2q)^2\}\). Its birth order is \(L=\max(8pq,(p-2q)^2)\ge(N^2+1)/2\). This also works for \(q=2\), with even semiprime product retained. The endpoint labels are distinct since one even, one odd. All such edges are born after size 32 (the smallest is 1–48). Thus **every** valid Lemoine edge is on a Hamiltonian path at birth and at every larger order. Conversely, a marked edge of the specified arithmetic type certifies the representation by the signed reconstruction. Existence of the mark at every N is precisely the still-missing prime-pair assertion, not a consequence of plain cycle existence.

Finite replay sieved all odd \(7\le N<2{,}000{,}000\), 999,997 targets, allowing 2 and excluding repeated primes. Each yielded an actual edge and, by the theorem, a spanning path at birth; largest least doubled prime was 619 at N=1,046,179. Sample cycles at birth with marks include N=7 (1–48), N=9 (1–80), N=11 (9–112, and on the both-odd-primes lane 1–120), and N=13 (49–120). Full cycle witnesses below. A cycle at a birth order need not persist with the same marked edge at subsequent sizes.

If only the height matters, the lower factor \(1/2\) is asymptotically sharp along infinitely many actual targets: \(8pq=(p-2q)^2\) as a real ratio means \(p/q=6\pm4\sqrt2\). Given large prime q, the prime number theorem provides a prime \(p=(6+4\sqrt2+o(1))q\); then the resulting target has a marked edge at height \(N^2/2+o(N^2)\). This does not prescribe N in advance.

**Why the existing Gerbicz lift does not create new marked witnesses.** A protected edge lifts via \(8m\mapsto49(8m)+c,\ d^2\mapsto49d^2-c\), \(|c|\le24\). On the lane with both primes odd the first label must still be 8 mod16, hence \(c\) is a multiple of 16. For odd \(|d|\ge3\), no other square lies within 24 of \((7d)^2\). At \(|d|=1\), neither of \(49\pm16\) is square. Thus only \(c=0\) can preserve the mark shape, but then the putative semiprime becomes \(49m\), which is not semiprime. This obstruction is specific to this one lift and this lane, not to every graph construction.

## A growing-cap theorem for the d ordering

Let \(F=F_i\) be either feeder quartic, \(F(k)=d s^2\). Write \(B(X;Y)\) for the set of distinct squarefree \(d\le X\) with a witness \(s\le Y\). Unlike the prior fixed-cap double limit, take
\[
Y=X^{1/4}/(\log X)^4 .
\]
Then on \(B(X;Y)\), ordered by d, the negative sign fractions tend to the *same* 62.8577% (fixed rail) and 85.5332% (two-cycle rail) from the earlier weighted local calculation. Both signs therefore separately contribute \(\gg X^{1/4}\) distinct d to the full ordering.

Proof. Let \(\rho(q)\) count roots \(F(k)=0\bmod q\). For each prime away from 2,3,5, the quartics have at most four simple roots, hence \(\rho(p^j)\le4\). At the bad primes, the counts are uniformly bounded in j. For the four-linear polynomial, sufficiently close to a root all other factors have bounded fixed valuations from the differences of roots. For the two quadratics there are no roots modulo 4, and at every odd p where a factor has a root it splits into distinct linear factors over \(\mathbb Z_p\); possible common residues at 5 are distinct roots in \(\mathbb Z_5\), with bounded valuations of their differences. The same argument gives the uniform bound there. CRT yields \(\rho(s^2)\ll 4^{\omega(s)}\le\tau_4(s)\), the count of ordered quadruple factorizations of s.

If \(F(k)=d s^2\) with \(d\le X\), then \(k\ll X^{1/4}\sqrt{s}\). Counting the permissible root classes gives, uniformly for \(2\le S\le Y\),
\[
\#\{d\le X:\exists k,\ S<s\le Y\}\ll
X^{1/4}\sum_{s>S}\frac{\tau_4(s)}{s^{3/2}}+
\sum_{s\le Y}\tau_4(s)
\ll X^{1/4}\frac{(\log(2S))^3}{\sqrt S}+
Y(\log(2Y))^3 .
\]
The divisor sum bound follows by summing three factors harmonically and bounding the possible fourth, and partial summation gives the first tail. This counts witnesses, which upper-bounds distinct d even when there are collisions. For the stated Y the second term is \(o(X^{1/4})\). Start at fixed S, where the previous exact local density and finite-collision argument apply, and send S to infinity; the displayed bound now makes the passage uniform **through the growing cap**. The same limit works for smaller caps tending to infinity, or \(Y=X^{1/4}/\log^{3+\epsilon}X\).

What would finish the unrestricted result: prove that distinct \(d\le X\) whose *least* square part exceeds Y contribute \(o(X^{1/4})\), or compute their signed density by a different method. In the block \(X/2<d\le X\) these witnesses would have \(k\gg X^{3/8}/(\log X)^2\). Counting ordinary Pell returns alone discards the other decisive constraint: the Pell x-coordinate must lie on \(k(k-1)-1\) (norm +1) or \(k(k-1)+1\) (norm −1). The tail beyond Y, and the unrestricted sign bias, are not established here.

Sources: [Gerbicz author comment](https://oeis.org/A090461), [Berlekamp–Guy](https://arxiv.org/abs/2002.03705), [polynomial squarefree parts (different rational-input setup)](https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.959/).

### Replays

Cycle counts: call this function on n=32..44 and read indices with zero use. Each returned nonzero edge count counts a complete cycle once.


```js
(n)=>{
const adj=Array.from({length:n},()=>[]), edges=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Number.isInteger(Math.sqrt(i+j+2))){let k=edges.length;edges.push([i+1,j+1]);adj[i].push([j,k]);adj[j].push([i,k]);}
let total=0,visits=0;const uses=new Float64Array(edges.length), seen=new Uint8Array(n), used=new Int16Array(n), deg=new Int16Array(adj.map(a=>a.length));
const s=adj.reduce((best,a,i)=>a.length<adj[best].length?i:best,0);let first=0;
const endEdges=new Int16Array(n);endEdges.fill(-1);for(const [v,e] of adj[s])endEdges[v]=e;
function dfs(u,depth){
 visits++;
 if(depth===n){
   if(endEdges[u]!==-1&&first<u){total++;for(let j=1;j<depth;j++)uses[used[j]]++;uses[endEdges[u]]++;}
   return;
 }
 let startable=0;
 for(let v=0;v<n;v++)if(!seen[v]){
   if(deg[v]+(endEdges[v]>=0?1:0)<2)return;
   if(endEdges[v]>=0)startable++;
 }
 if(!startable)return;
 for(const [v] of adj[u])if(!seen[v])deg[v]--;
 for(const [v,e] of adj[u])if(!seen[v]&&(depth+1===n||deg[v])){
  seen[v]=1;used[depth]=e;if(depth===1)first=v;dfs(v,depth+1);seen[v]=0;
 }
 for(const [v] of adj[u])if(!seen[v])deg[v]++;
}
seen[s]=1;dfs(s,1);
if(!Number.isSafeInteger(total)||uses.some(a=>!Number.isSafeInteger(a)))throw "count overflow";
return {n,total,visits,edges,uses:[...uses]};
}
```

Small paths (n: [count, total edges, unused edge list]):

```json
{"2":[0,0,[]],"3":[0,1,[[1,3]]],"4":[0,1,[[1,3]]],"5":[0,2,[[1,3],[4,5]]],"6":[0,3,[[1,3],[4,5],[3,6]]],"7":[0,4,[[1,3],[4,5],[3,6],[2,7]]],"8":[0,5,[[1,3],[4,5],[3,6],[2,7],[1,8]]],"9":[0,6,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9]]],"10":[0,7,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10]]],"11":[0,8,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11]]],"12":[0,9,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11],[4,12]]],"13":[0,11,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11],[4,12],[3,13],[12,13]]],"14":[0,13,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11],[4,12],[3,13],[12,13],[2,14],[11,14]]],"15":[1,15,[[1,3]]],"16":[1,16,[[1,3]]],"17":[1,17,[[1,3]]],"18":[0,18,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11],[4,12],[3,13],[12,13],[2,14],[11,14],[1,15],[10,15],[9,16],[8,17],[7,18]]],"19":[0,20,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11],[4,12],[3,13],[12,13],[2,14],[11,14],[1,15],[10,15],[9,16],[8,17],[7,18],[6,19],[17,19]]],"20":[0,22,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11],[4,12],[3,13],[12,13],[2,14],[11,14],[1,15],[10,15],[9,16],[8,17],[7,18],[6,19],[17,19],[5,20],[16,20]]],"21":[0,24,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11],[4,12],[3,13],[12,13],[2,14],[11,14],[1,15],[10,15],[9,16],[8,17],[7,18],[6,19],[17,19],[5,20],[16,20],[4,21],[15,21]]],"22":[0,26,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11],[4,12],[3,13],[12,13],[2,14],[11,14],[1,15],[10,15],[9,16],[8,17],[7,18],[6,19],[17,19],[5,20],[16,20],[4,21],[15,21],[3,22],[14,22]]],"23":[3,28,[[4,5],[3,6],[3,13],[1,15]]],"24":[0,30,[[1,3],[4,5],[3,6],[2,7],[1,8],[7,9],[6,10],[5,11],[4,12],[3,13],[12,13],[2,14],[11,14],[1,15],[10,15],[9,16],[8,17],[7,18],[6,19],[17,19],[5,20],[16,20],[4,21],[15,21],[3,22],[14,22],[2,23],[13,23],[1,24],[12,24]]],"25":[10,32,[[1,15]]],"26":[12,34,[[1,3]]],"27":[35,36,[]],"28":[52,38,[[7,9]]],"29":[19,40,[[2,7],[7,9],[5,20]]],"30":[20,42,[[2,7],[7,9],[5,20]]],"31":[349,44,[[7,9]]]}
```

Literal cycles [n,marked endpoint,marked endpoint,cycle]:

```json
[[48,48,1,[48,1,35,29,20,44,5,31,18,46,3,22,14,11,38,43,21,15,34,47,2,7,42,39,25,24,40,41,8,28,36,45,4,32,17,19,30,6,10,26,23,13,12,37,27,9,16,33]],[80,80,1,[80,1,63,58,42,39,61,60,40,9,72,49,51,70,30,19,62,59,22,78,66,55,45,36,64,17,32,68,76,24,57,43,38,11,53,47,34,15,21,28,8,73,71,50,14,2,79,65,35,29,7,74,26,10,6,75,25,56,44,5,20,16,48,52,69,31,18,46,54,27,37,12,4,77,67,33,3,13,23,41]],[112,112,9,[112,9,72,97,47,53,68,101,43,78,91,105,64,17,104,65,79,21,100,96,73,71,50,94,102,19,30,70,51,49,32,89,55,66,103,93,28,8,92,29,52,69,31,18,7,74,95,26,38,106,63,81,40,41,80,20,44,77,67,54,90,10,111,58,6,75,46,98,23,2,62,82,39,42,22,27,37,107,14,86,83,61,60,84,16,48,33,3,13,108,36,85,15,34,87,109,35,1,99,45,4,12,88,56,25,11,110,59,5,76,24,57]],[120,120,1,[120,1,63,106,119,50,71,73,96,100,69,31,113,112,84,85,111,58,86,110,115,81,88,33,48,52,29,92,8,56,44,77,67,102,94,75,46,35,65,104,40,60,21,15,66,103,18,82,114,55,89,107,14,11,70,30,34,87,109,12,37,27,117,4,32,68,101,20,5,59,62,19,17,83,38,43,6,10,54,90,79,2,98,23,41,80,64,57,7,9,16,105,91,78,118,26,74,95,49,72,97,47,53,116,28,93,51,13,3,61,108,36,45,99,22,42,39,25,24,76]],[120,120,49,[120,49,72,97,47,74,70,99,22,59,110,86,58,111,85,84,112,113,83,61,60,21,100,96,73,71,98,46,35,65,104,92,29,115,81,63,106,119,50,94,102,42,79,117,52,69,75,6,19,17,64,105,39,82,62,2,14,107,118,78,43,101,20,44,77,67,54,27,37,12,4,32,68,53,91,30,51,93,103,18,31,90,10,15,66,34,87,109,116,5,95,26,38,11,89,80,1,48,16,9,40,41,23,13,3,33,88,108,36,28,8,56,25,24,57,7,114,55,45,76]]]
```

Prime sieve replay: sieve to 2000000; for odd N=7,...,1999999, scan primes q starting at 2 through (N−3)/2 and accept when p=N−2q is prime and p≠q. The sharp sample birth orders for N≤33 are [N,q,L]:

```json
[[7,2,48],[9,2,80],[11,2,112],[13,5,120],[15,2,176],[17,7,168],[19,7,280],[21,2,272],[23,2,304],[25,11,361],[27,2,368],[29,13,529],[31,13,520],[33,2,625]]
```
