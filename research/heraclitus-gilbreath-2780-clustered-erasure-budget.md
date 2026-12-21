# Clustered raw reads at the new 2,780-gap Gilbreath apex

Use [Neményi’s exact uneven-quota certificate](https://github.com/eliottcassidy2000/math/blob/af3bef77b0ddec9169d7f4f7e27e0a588c018d81/research/nemenyi-gilbreath-2780-uneven-terminal-height-quotas.md) at the old prime anchor 80,420,113. This inherited finite result permits 2,780 arbitrary positive synthetic half-gaps at cap 8,192. The **original** prime-2 wall still requires no appended reads. The separate normalized apex is 1 XOR the half-gap parities at offsets 1498, 1500, 1754, 1756, 2522, 2524, 2778, 2780, as evaluated in the source.

The [2,450-gap read model](https://github.com/eliottcassidy2000/math/blob/298d52592cd7552329ce7ddd96f59f53092a1a3f/research/heraclitus-gilbreath-2450-half-gap-and-endpoint-mixed-budget.md) extends through the new cap: the exact costs at width k=1497+q for 1≤q≤1283 are 2^popcount(q) with endpoint residues only and 2^(popcount(q)−(q odd)) if half-gap parities are also available. This gives the following sharp budget table, even for adaptive clean reads.

| budget | endpoints only | mixed raw |
|---:|---:|---:|
|1|1497|1498|
|2|2521|2522|
|4|2777|2778|
|8|2779|2780|
|16|2780|2780|

At full width the exact fault results are:

| read model and allowed fault | fixed | adaptive |
|---|---:|---:|
| no fault | 8 | 8 |
| one announced erasure, no repeats | **20** | **10** |
| one announced erasure, fresh repeats | 16 | 9 |
| one silent lie, no repeats | impossible | impossible |
| one silent lie, fresh repeats | 24 | 17 |

The new fixed distinct-read saving is a real difference from isolated pairs: protecting the eight gap queries separately needs 24 distinct reads, but four clusters of four terminal endpoints each can share protection. The original wall does not require this protection.

## Four terminal clusters

Write e_i for cumulative half-gap parity, known e_0=0. Each raw query is an edge, either 0–i (an endpoint) or (i−1)–i (a half-gap). The apex is an affine function of the e_i with terminal set T, and all endpoint assignments are legal in the synthetic model using half-gaps 1 and 2. At the new cap the terminals form four disjoint consecutive runs:
```
 1497..1500, 1753..1756, 2521..2524, 2777..2780.
```
Each run `a,a+1,a+2,a+3` is charged by the first and third consecutive gaps. It can also be read as the XOR of its outside endpoint residues and its middle gap. The two reads of the charge use disjoint physical query sets, two and three respectively. Hence five distinct reads protect one run against one announced erasure; four runs cost 20. For a matching fixed lower bound every terminal must have read-degree at least two: an erased sole incident edge would hide that single-endpoint flip. For each four-vertex run there are at most three internal edges. If a fixed bank uses a internal edges and b external edges incident to its terminals, then 2a+b≥8, so a+b≥8−a≥5. No raw edge meets two terminal runs. Sum over four runs. In fact, at every odd q the same argument gives |T| plus the number of terminal runs, since each run then has even size and its full path together with its two external endpoint-to-anchor edges supplies the two disjoint reads.

For the adaptive distinct-read count, use eight gap queries and read both endpoints of any erased gap, for at most ten attempts. Against a nine-attempt strategy, erase its first query if it is a selected gap. Eight successful reads would then need to touch every terminal exactly once, hence be a perfect matching in the four terminal paths. This matching is unique, by peeling the end vertex of each path, and the erased gap is part of it. If the strategy instead begins with a different query, let it succeed and erase the second attempted read. The first query is not in the unique matching, so again eight successful reads cannot suffice. At most one fault is being used. A single unannounced error with no repeats remains impossible even for adaptive reads: a flip of the last endpoint toggles only the final endpoint read and final gap read.

[Lagrange’s degree adversary with fresh repeats](https://github.com/eliottcassidy2000/math/blob/139933fb3399ce836f8ec6980d8b8ceeb7ae859e/research/lagrange-gilbreath-2450-adaptive-raw-repeat-exact-budget.md) did not need gaps outside the selected matching to touch at most one terminal. It used only that each read touches at most two terminals, and the eight selected gaps give independent coordinate reads. Its exact arbitrary-repeat formulas therefore carry over with m=8: 8(e+1)+e+s adaptive, 8(2e+s+1) fixed for e lies and s erasures. They give the corresponding rows of the table. In particular, querying each selected gap twice uses 16 fixed reads with one announced erasure, below the 20 required when all reads must be distinct.

## Exact replay of the boundary

```js
const N=4692519,R=[];
for(let k=1;k<=2780;k++){
 const d=N+k-1,sel=i=>i>=1&&i<=k&&((N+i-1)&d)===N+i-1;
 const T=[];for(let i=1;i<=k;i++)if(sel(i)!==sel(i+1))T.push(i);
 const U=new Set(T);let p=[0,Infinity];
 for(let i=k;i>=1;i--){
  let q=[Infinity,Infinity];
  for(let a=0;a<2;a++)for(let b=0;b<2;b++)
   q[a]=Math.min(q[a],p[b]+a+((U.has(i)?1:0)^a^b));
  p=q;
 }
 R.push([k,T.length,Math.min(...p)]);
 if(k===2780&&(T.length!==16||T.filter(x=>!U.has(x-1)).join()!=="1497,1753,2521,2777"))
  throw Error("terminal clusters");
}
const got=Array.from({length:5},(_,j)=>[1,2].map(i=>R.findLast(x=>x[i]<=2**j)[0]).join("/"));
if(got.join()!=="1497/1498,2521/2522,2777/2778,2779/2780,2780/2780")throw Error(got);
```

The certificates are for finite bounded synthetic append tapes and the separate normalized readout; they do not settle the prime-gap conjecture.
