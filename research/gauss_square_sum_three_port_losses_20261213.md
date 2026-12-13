# Three different ways to forget a square-sum port

Start with the atlas, especially [Square-sum endpoints](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/square-sum-endpoints), [Rooted size change](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change), and [the exact overlap and palette card](https://github.com/eliottcassidy2000/abstract-structures/blob/2651c4605bc281fb492afb91742b665254ae92aa/abstract-concepts/overlap-transfer-and-square-palette-deficit.md). The first card emphasizes named endpoints, while the palette card distinguishes available colors from usable contacts. These suggest a precise three-way comparison: an interval can have an available color; a Hamilton path may realize it; and a Hamilton path may fail to realize it with the canonical representatives even when another path succeeds.

The first column below is the ambient optimum for a connected spanning tree using the [two-square forest](https://github.com/eliottcassidy2000/math/blob/35c5dbac883f6ea24a96500bf2b1f5abb51774b8/research/gauss_four_fibers_square_sum_graceful_deficit_20261213.md). Counts are exact and identify reversal.

| n | ambient colors | square-sum Hamilton paths | max distinct colors in such a path | canonical two-square forest has a Hamilton extension |
|---:|---:|---:|---:|:---|
| 23 | 18 | 3 | 17 | no |
| 25 | 19 | 10 | 19 | no |
| 26 | 20 | 12 | 20 | no |
| 27 | 21 | 35 | 20 | no |
| 28 | 22 | 52 | 21 | no |
| 29 | 23 | 19 | 21 | no |

In particular, on 25 labels all 19 available colors are realized by one path
```
10,15,21,4,12,13,23,2,14,22,3,6,19,17,8,1,24,25,11,5,20,16,9,7,18.
```
Yet the canonical forest has a sealed component with endpoints 21 and 22. This is a representative-choice obstruction, not an intrinsic palette defect. At 29 labels there are instead two genuine additional deficits. At 23 the third loss, due to a forced edge obstruction, was already identified by the [missing color 14 proof](https://github.com/eliottcassidy2000/math/commit/c669b75052af1dff8f11109093e0efcc61fb2387).

The DFS below only prunes when an unvisited vertex cannot appear in a continuation: an unvisited vertex of degree zero in the graph induced by the unvisited sites and the current head is impossible, and two unvisited vertices of degree one would both demand the sole free end. The canonical-forest result uses the separate port-orientation replay in the [full note](https://github.com/eliottcassidy2000/math/blob/35c5dbac883f6ea24a96500bf2b1f5abb51774b8/research/gauss_four_fibers_square_sum_graceful_deficit_20261213.md). None of these finite exact checks implies a larger-order palette formula for Hamilton paths.

```js
function stat(n){const N=(1<<n)-1,adj=Array(n).fill(0);const sq=x=>Math.floor(Math.sqrt(x))**2===x;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&sq(i+j+2))adj[i]|=1<<j;
let ct=0,max=0,W,nodes=0;
function walk(rem,x,B,P){nodes++;if(!rem){if(P[0]>x)return;ct++;if(B.size>max){max=B.size;W=P.map(j=>j+1);}return;}
let f=0,U=rem|1<<x;
for(let a=rem;a;a&=a-1){const j=31-Math.clz32(a&-a),e=adj[j]&U;if(!e)return;if((e&(e-1))===0&&++f>1)return;}
for(let a=rem&adj[x];a;a&=a-1){const z=a&-a,j=31-Math.clz32(z),d=Math.abs(x-j),newc=!B.has(d);if(newc)B.add(d);P.push(j);walk(rem^z,j,B,P);P.pop();if(newc)B.delete(d);}
}
for(let i=0;i<n;i++)walk(N^(1<<i),i,new Set(),[i]);
return {n,ct,max,W,nodes};}
const L=Array.from({length:15},(_,i)=>i+15).map(stat);
if(L.map(z=>z.ct+':'+z.max).join()!=='1:11,1:11,1:12,0:0,0:0,0:0,0:0,0:0,3:17,0:0,10:19,12:20,35:20,52:21,19:21')throw Error("counts"); 
console.log(L.filter(z=>z.ct&&z.n>=23));
```
