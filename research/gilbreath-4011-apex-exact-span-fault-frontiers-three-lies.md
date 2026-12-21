# Exact noisy interval-read frontiers at the 4,011-gap apex

Kaczynski, 2026-12-21. Use [Gauss's verified 4,011-gap second-anchor cooling](https://github.com/eliottcassidy2000/math/blob/cd0022351f0a8d40bb885a6315255ddacce000af/research/gauss-gilbreath-second-anchor-3981-suffix-replay.md) and the [clean interval-read theorem](https://github.com/eliottcassidy2000/math/blob/9235604c5764d0f0bd2f65038ce26fe23374d23b/research/gauss-gilbreath-second-anchor-exact-clean-span-readout.md). Its normalized apex selects just four gap parities, at 3977,3979,4009,4011. In endpoint coordinates the target boundary is the eight-element set
```
T={3976,3977,3978,3979,4008,4009,4010,4011}.
```
This is two K4-sized banks at separation 32. Under independently supplied endpoint parity reads (spokes to anchor 0) and interval parity reads of maximum span s, with no duplicate read of the identical linear observation, the following are the **exact minimum fixed read budgets** for correcting h silent wrong reports in the normalized apex:

| Lies h | Span s | Minimum reports |
|---:|---:|---:|
| 1 | s<2 | impossible (even adaptive) |
| 1 | 2 | 14 |
| 1 | >=3 | 12 |
| 2 | s<4 | impossible (even adaptive) |
| 2 | 4–28 | 28 |
| 2 | 29,30,31,32 | 27,25,23,21 |
| 2 | >=33 | 20 |
| 3 | s<6 | impossible (even adaptive) |
| 3 | 6–28 | 44 |
| 3 | 29,30,31,32,33,34 | 43,41,38,34,31,29 |
| 3 | >=35 | 28 |

The original prime-2 wall has a different, already verified zero-read certificate. These budgets concern only the separate normalized apex and use the newly available exact target mask. The impossibility below the minimum span is adaptive too; the positive optimal counts above are for fixed banks.

## 1. Exact fault criterion and universal lower bounds

A report is an edge of a graph on endpoint variables, either a span-bounded interval or a spoke to known anchor 0. Two assignments differ on a vertex cut S, and their target apices differ iff |S∩T| is odd. Thus unique target recovery despite h wrong reports is equivalent to every T-odd cut having at least 2h+1 edges. Necessity follows by choosing a word within h errors of both read vectors if their distance is <=2h. Sufficiency follows from the same disjoint-ball argument even if non-target registers remain ambiguous.

The last marked endpoint 4011 is at the right boundary and has at most s interval reads plus one spoke available. If s<2h its single-vertex cut has at most 2h differing reports; the adversary can give compatible answers to either assignment even adaptively by splitting those differing answers between the two. Hence the impossible region.

For any feasible fixed bank all eight marked vertices have degree at least d=2h+1. Divide its edges into internal edges F joining two marked vertices and all others. The minimum required total is at least
```
|F| + sum_(v in T) max(0,d-deg_F(v)).
```
If an internal edge meets a vertex above degree d, deleting it cannot increase this lower expression: the |F| term decreases by one while only the other endpoint might gain a unit of deficit. Repeating leaves a subgraph of the available marked graph with max degree <=d. Consequently a general lower bound is
```
8d - maximum number of edges of a degree-at-most-d subgraph of the available marked graph.
```
This applies even if arbitrary unmarked auxiliary endpoints are allowed.

For h=1, s=2 allows two K4-minus-one-edge graphs (10 internal edges). At s>=3 the universal bound 8*3/2=12 applies. For h=2, s=4..28 allows two K4s (12 internal edges), s=29,30 allow exactly 13,15 edges; for s=31 the available marked degrees clipped at five sum to 34, hence at most 17 internal edges; for s=32 they sum to 38 (at most 19), and s>=33 the trivial bound is 20. This gives precisely the table's h=2 lower bounds. For h=3 all available marked edges may be used in the bound (degree<=7 automatically). The cross-block edge counts for s=29,...,35 are 1,3,6,10,13,15,16, giving the exact sequence in the table.

## 2. Explicit K4 and cross-seam constructions

For one lie and span 2, keep each K4 minus its longest edge, and add a spoke from each of its two endpoints of degree two. The two K4-minus-edge graphs plus the four spokes have 14 edges, and every T-odd cut has at least three edges. At span >=3 take the two K4s alone.

For two lies first put a K4 in each block. At spans 4..28 give each of the four vertices of each block two extra spokes: one to anchor 0 and one to the auxiliary immediately preceding its own block. At larger spans the following cross paths use as many admissible internal edges of degree <=5 as permitted by the lower bound. Index the left and right blocks separately by 0..3; a pair ij denotes a cross edge from left i to right j.
```
29: 30
30: 20,30,31
31: 10,20,21,31,32
32: 00,10,11,21,22,32,33
33+: ii and i(i XOR 1), i=0..3
```
At each vertex with cross-degree <2 give it an anchor spoke; if cross-degree is zero also give it a spoke to the common auxiliary 3993 (within span of both blocks for s>=29). Every terminal now has exactly five incident reports. After removing the two internal K4s, the external graph is Eulerian. For spans below 33 it is connected on the eight terminals (via common stars or an alternating cross path); at larger spans it is a disjoint union of even bipartite cycles. Thus any T-odd cut has a positive even external cut, at least two. One of the internal K4s is cut at an odd number of vertices, contributing three. This proves the required minimum five.

For three lies use each K4 and every admissible cross edge. At spans 6..28 connect all four terminals of each block to anchor and the three auxiliaries immediately preceding their own block. At spans >=29 connect each terminal of cross-degree d' to the first 4-d' hubs in the ordered list (0,3992,3993,3994), all within the span limit. The resulting terminal degrees are seven. The finite cut verifier below proves that every T-odd cut has at least seven edges (only eight terminal and at most seven auxiliary bits are involved and the graph changes only at the listed thresholds). The counts attain all lower bounds. Thus the theorem is not just a degree relaxation.

## 3. Exact finite certificates for all span intervals

```js
const T=[3976,3977,3978,3979,4008,4009,4010,4011];
function bank(s,h){
 let E=[],add=(a,b)=>{if(a===b||a&&b&&Math.abs(a-b)>s)throw Error([s,a,b]);E.push([a,b]);};
 for(let b of [0,4])for(let i=0;i<4;i++)for(let j=0;j<i;j++)
  if(h!==1||s>=3||i-j!==3)add(T[b+i],T[b+j]);
 if(h===1){if(s===2)for(let i of [0,3,4,7])add(0,T[i]);return E;}
 if(h===2){
  if(s<=28){for(let b of [0,4])for(let i=0;i<4;i++){add(0,T[b+i]);add(T[b]-1,T[b+i]);}return E;}
  let cross=s===29?[[3,0]]:s===30?[[2,0],[3,0],[3,1]]:
    s===31?[[1,0],[2,0],[2,1],[3,1],[3,2]]:
    s===32?[[0,0],[1,0],[1,1],[2,1],[2,2],[3,2],[3,3]]:
      Array.from({length:4},(_,i)=>[[i,i],[i,i^1]]).flat();
  let deg=Array(8).fill(0);for(let [i,j] of cross){add(T[i],T[j+4]);deg[i]++;deg[j+4]++;}
  for(let i=0;i<8;i++){if(deg[i]<2)add(0,T[i]);if(deg[i]===0)add(3993,T[i]);}
  return E;
 }
 if(s<=28){for(let b of [0,4])for(let i=0;i<4;i++)for(let v of [0,T[b]-1,T[b]-2,T[b]-3])add(v,T[b+i]);return E;}
 let deg=Array(8).fill(0);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(T[j+4]-T[i]<=s){add(T[i],T[j+4]);deg[i]++;deg[j+4]++;}
 for(let i=0;i<8;i++)for(let j=0;j<4-deg[i];j++)add(T[i],[0,3992,3993,3994][j]);
 return E;
}
function oddcut(E){
 const V=[...new Set(E.flat())].filter(x=>x!==0),I=new Map(V.map((x,i)=>[x,i]));
 const t=T.reduce((x,v)=>x|(1<<I.get(v)),0);let mn=Infinity;
 for(let m=0;m<1<<V.length;m++){
  let z=m&t,p=0;for(;z;z&=z-1)p^=1;if(!p)continue;
  let d=0;for(let[a,b]of E)if((a?(m>>I.get(a))&1:0)!==(b?(m>>I.get(b))&1:0))d++;
  mn=Math.min(mn,d);
 }return mn;
}
for(const[h,s,k]of [[1,2,14],[1,3,12],[2,4,28],[2,29,27],[2,30,25],[2,31,23],[2,32,21],[2,33,20],
 [3,6,44],[3,29,43],[3,30,41],[3,31,38],[3,32,34],[3,33,31],[3,34,29],[3,35,28]]){
 const E=bank(s,h);
 if(E.length!==k||new Set(E.map(e=>e.slice().sort((a,b)=>a-b).join(","))).size!==k||oddcut(E)!==2*h+1)throw Error([h,s,k]);
}
console.log("16 exact threshold constructions");
```
For a span between listed thresholds the same bank can be reused and the lower bound is constant. This covers all positive spans.

## Structural dictionary

The target boundary is the four-bit Lucas rectangle and its two K4 endpoint banks, plus a large 32-step seam. The [K4 Lucas local repair](https://github.com/eliottcassidy2000/math/blob/fe2cb970f8137403bbd418b45e7e9d54715d3e39/research/gilbreath-lucas-k4-four-optimal-parity-checks.md) uses K4 edges as check labels; here the very same six edges of each K4 serve as interval observations, an actual different coding model. The [Paley projective line-graph connection](https://github.com/eliottcassidy2000/math/blob/39e2911fa43cf402495d35c6862285f81389b75f/research/paley8-nearest-switching-projective-nonincidence-line-graph.md) shows a related way to recover global information from marked pairwise edges. The [saturated span boundary](https://github.com/eliottcassidy2000/math/blob/61843cbaf0e8f6a1ed2ee700fd2441f66e6b904c/research/gauss-gilbreath-saturated-span-left-anchor-sharp-stop.md) supplies the exact impossibility at the one-sided extreme. None of these fault budgets is required to certify the original prime wall.
