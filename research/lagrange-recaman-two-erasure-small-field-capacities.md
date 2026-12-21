# Sharp small-field ranks for two missing tournament matchings

The full-rate result for [two matching erasures](https://github.com/eliottcassidy2000/math/blob/ad94a05d2fd8c85fcf622222c51a4f8778576efc/research/cauchy-recaman-two-erasure-exact-prime-threshold-all-layers.md) characterizes when two redundancy dimensions suffice. Here the projective packing bound is attained for the following small-field cases, where three or more redundancy dimensions are often forced. This extends the earlier [complete five- and six-layer table](https://github.com/eliottcassidy2000/math/blob/379714b79be3fd911bf8794eacbfdcc8a55333b3/research/nemenyi-recaman-packed-layers-two-erasure-capacity.md) at the listed parameters.

| Layers | Prime | Minimum redundancy | Exact generator capacity |
|---:|---:|---:|---:|
| 7 | 5 | 3 | 12 |
| 7 | 7 | 3 | 12 |
| 7 | 11 | 3 | 12 |
| 7 | 13 | 3 | 12 |
| 7 | 17 | 3 | 12 |
| 7 | 19 | 3 | 12 |
| 7 | 23 | 2 | 13 |
| 8 | 5 | 3 | 18 |
| 8 | 7 | 3 | 18 |
| 8 | 29 | 2 | 19 |
| 9 | 3 | 4 | 24 |
| 9 | 7 | 3 | 25 |
| 10 | 3 | 5 | 31 |
| 11 | 3 | 5 | 40 |
| 12 | 3 | 5 | 50 |

The exact values are conditional on the **matching-only model** (no extra intralayer observations). No values are asserted at parameters absent from the table.

## Why the certificates prove optimality

Let (U) be the cycle space of (K_h) and (b=\binom{h-1}{2}). Deleting two edges leaves the graph connected. Thus projection (U\to\mathbb F_p^2) on any two named edges is onto: first place the prescribed values on those edges, then balance the residual divergence along a spanning tree that avoids them. A transmission (T:U\to K) retains its rank after deletion of those two edges exactly when its kernel still projects onto those coordinates. If it does, one subtracts a kernel representative to erase the two coordinates. Conversely, subtract a surviving representative of the same transmission value from any preimage of the given coordinate pair.

Therefore the coordinate columns of the kernel must be nonzero on every edge and nonproportional on every pair. If the kernel dimension is (s), this implies (\binom h2\le (p^s-1)/(p-1)). Each witness below is an (s)-tuple of balanced circulations with precisely those column properties at the least possible (s). The rows have rank (s) automatically (otherwise there would be too few projective addresses), and quotienting by them attains exactly (b-s). Orient all edges from the smaller index to the larger. For the corresponding uncolored tournament the between-layer degree gaps survive two deletions: the group size (p^{b-s}) in these witnesses exceeds 4. Thus the graph readout is not merely valid for already named layers.

## Exact certificates 

Each (W) lists columns in lexicographic edge order (0\le i<j<h). They were found by updates along signed triangles, which maintain balance, but validation uses only the following arithmetic and no random choices.

```js
const cases=[
{"h":7,"p":5,"s":3,"d":12,"W":[[1,0,4],[3,3,3],[3,2,3],[2,4,2],[1,2,2],[0,4,1],[2,2,1],[4,0,0],[4,2,3],[4,1,1],[2,0,4],[0,2,1],[2,1,3],[1,1,0],[2,1,0],[0,0,3],[0,1,0],[2,3,1],[0,4,4],[3,3,2],[1,4,2]]},
{"h":7,"p":7,"s":3,"d":12,"W":[[3,2,1],[4,2,6],[6,0,6],[6,4,6],[4,1,0],[5,5,2],[6,2,3],[6,2,1],[6,6,6],[6,6,0],[0,0,5],[0,6,5],[2,5,4],[0,1,1],[1,6,6],[4,6,6],[3,4,2],[5,5,4],[5,4,5],[6,3,3],[4,2,1]]},
{"h":7,"p":11,"s":3,"d":12,"W":[[1,8,8],[10,0,6],[10,7,2],[5,4,0],[7,5,1],[0,9,5],[6,1,0],[3,2,9],[9,10,2],[9,2,6],[7,4,2],[4,3,7],[8,0,8],[8,3,6],[7,6,7],[1,4,4],[10,6,10],[6,2,4],[10,10,8],[2,8,6],[0,4,9]]},
{"h":7,"p":13,"s":3,"d":12,"W":[[11,4,9],[9,5,8],[12,3,2],[6,5,1],[11,5,11],[3,4,8],[0,3,9],[6,1,6],[10,1,1],[0,3,8],[8,9,11],[10,4,9],[4,9,2],[11,5,0],[10,3,6],[4,8,11],[4,8,10],[7,5,9],[5,8,12],[6,2,3],[5,3,2]]},
{"h":7,"p":17,"s":3,"d":12,"W":[[12,7,1],[9,4,3],[5,2,5],[7,3,5],[8,8,4],[10,10,16],[4,3,3],[10,11,8],[14,1,16],[6,10,7],[12,16,1],[6,2,4],[11,8,8],[16,10,9],[14,4,2],[10,4,2],[5,13,3],[6,15,12],[5,0,16],[3,16,15],[6,7,5]]},
{"h":7,"p":19,"s":3,"d":12,"W":[[10,16,16],[13,0,15],[15,0,14],[6,18,14],[15,5,0],[17,18,17],[0,0,3],[6,4,15],[0,13,17],[13,7,18],[10,11,1],[6,17,11],[13,11,3],[16,14,6],[16,15,17],[12,13,0],[18,3,3],[16,5,18],[18,4,7],[13,13,8],[4,14,15]]},
{"h":7,"p":23,"s":2,"d":13,"W":[[8,7],[19,13],[6,22],[15,22],[9,2],[12,3],[9,18],[11,9],[22,16],[0,4],[12,6],[15,18],[20,13],[15,14],[1,9],[11,12],[2,13],[19,1],[5,8],[17,9],[8,18]]},
{"h":8,"p":5,"s":3,"d":18,"W":[[2,0,3],[0,1,1],[3,0,4],[3,3,0],[2,3,4],[4,1,4],[1,2,4],[0,4,0],[0,2,4],[4,4,4],[3,2,2],[1,2,3],[4,1,0],[1,3,1],[2,0,0],[3,3,4],[2,3,1],[2,1,0],[0,3,2],[3,4,4],[1,3,4],[0,0,4],[2,4,0],[2,2,4],[0,4,2],[4,2,3],[4,4,1],[4,3,4]]},
{"h":8,"p":7,"s":3,"d":18,"W":[[6,5,2],[3,6,0],[3,0,3],[6,4,4],[0,1,4],[0,5,2],[3,0,6],[6,1,3],[5,5,4],[2,2,2],[6,4,3],[2,5,0],[6,2,4],[3,1,6],[3,3,5],[4,2,0],[5,4,5],[1,4,1],[6,5,6],[0,0,1],[6,4,6],[6,4,0],[4,4,3],[1,1,3],[5,2,4],[4,2,3],[3,2,1],[4,0,5]]},
{"h":8,"p":29,"s":2,"d":19,"W":[[5,25],[28,2],[1,25],[1,3],[28,22],[26,23],[27,16],[25,20],[27,20],[18,18],[18,0],[23,20],[10,5],[1,4],[16,5],[1,6],[25,12],[10,24],[11,18],[24,26],[0,7],[23,27],[6,4],[19,25],[21,15],[9,4],[10,25],[15,4]]},
{"h":9,"p":3,"s":4,"d":24,"W":[[2,0,2,0],[1,2,1,0],[0,0,2,2],[2,1,0,1],[2,0,0,1],[1,0,2,1],[2,0,2,1],[2,0,0,0],[1,0,1,1],[2,2,1,1],[0,2,2,1],[0,0,1,0],[2,2,0,2],[1,1,1,2],[2,2,2,2],[0,1,2,0],[0,1,1,1],[0,2,1,1],[0,2,0,2],[0,1,2,1],[2,1,2,2],[1,2,0,0],[2,2,0,1],[2,1,1,2],[1,0,2,2],[2,1,2,1],[0,0,0,2],[0,1,1,0],[1,2,2,2],[2,0,0,2],[2,2,1,2],[1,1,0,0],[1,1,1,0],[0,2,0,0],[1,0,2,0],[0,1,0,2]]},
{"h":9,"p":7,"s":3,"d":25,"W":[[1,0,5],[4,1,6],[2,3,5],[4,5,3],[1,0,6],[2,3,1],[0,2,3],[0,0,6],[1,1,3],[4,6,1],[3,3,1],[6,6,5],[1,5,1],[1,4,5],[6,3,3],[6,4,4],[0,4,3],[2,2,0],[3,0,5],[6,1,5],[2,5,6],[2,4,5],[2,4,6],[2,6,3],[2,3,0],[4,3,3],[2,1,5],[3,6,6],[0,2,0],[4,0,1],[4,3,2],[6,5,6],[3,5,0],[4,5,0],[4,4,4],[5,1,5]]},
{"h":10,"p":3,"s":5,"d":31,"W":[[0,0,2,0,0],[2,1,2,0,0],[2,2,1,1,0],[0,2,0,1,0],[1,0,2,2,0],[2,2,0,2,2],[0,1,2,0,2],[1,2,1,0,2],[1,2,2,0,0],[0,0,0,0,2],[0,2,2,0,1],[1,2,1,2,1],[2,0,0,0,1],[1,1,2,2,2],[0,1,1,0,1],[1,0,0,0,0],[1,0,2,2,1],[2,1,0,0,2],[1,1,1,2,0],[0,2,1,0,2],[1,2,0,1,0],[0,0,0,2,0],[0,1,1,1,2],[1,0,2,0,2],[0,1,2,1,0],[0,0,2,1,0],[2,2,2,0,2],[2,0,2,2,1],[0,0,1,2,1],[0,2,0,1,2],[1,2,1,2,0],[2,2,1,0,2],[0,0,2,0,2],[2,1,0,1,1],[0,1,0,0,2],[0,1,1,2,2],[2,0,0,2,2],[0,2,0,2,0],[2,1,2,2,2],[1,0,2,1,1],[1,2,0,0,0],[0,2,1,0,0],[0,0,2,2,0],[2,2,1,2,0],[2,2,2,2,0]]},
{"h":11,"p":3,"s":5,"d":40,"W":[[0,2,2,0,2],[0,2,2,2,2],[0,2,1,2,2],[0,0,2,1,0],[1,1,2,1,1],[0,1,1,1,0],[0,0,2,2,1],[0,0,1,1,0],[1,0,1,1,0],[1,1,1,1,1],[0,2,1,0,0],[2,0,2,2,2],[0,1,2,1,2],[0,1,0,0,1],[2,0,1,0,0],[1,2,0,1,0],[1,1,0,1,1],[0,1,0,0,0],[0,0,2,1,2],[2,0,0,2,1],[0,2,0,2,0],[2,2,1,1,2],[0,2,0,2,1],[1,1,0,0,0],[0,2,2,0,0],[2,1,2,2,2],[2,0,1,2,2],[1,2,2,1,2],[2,2,2,0,1],[1,1,1,0,0],[2,2,1,0,1],[1,0,2,1,0],[0,2,1,0,1],[0,2,0,1,0],[1,1,2,0,0],[0,2,2,1,0],[2,2,2,0,2],[1,2,1,2,2],[2,0,2,0,1],[1,1,0,2,2],[2,0,1,1,1],[2,1,0,0,1],[1,0,1,0,1],[1,2,1,0,0],[0,1,1,1,2],[2,0,2,1,0],[2,1,0,0,2],[0,2,0,0,1],[1,0,1,1,2],[0,0,2,0,2],[1,0,1,0,0],[0,2,1,1,0],[1,0,0,1,1],[2,0,0,1,1],[2,2,2,1,0]]},
{"h":12,"p":3,"s":5,"d":50,"W":[[1,2,0,1,2],[0,0,2,0,0],[1,0,2,0,0],[2,0,2,0,1],[0,2,1,2,1],[1,0,1,2,2],[2,1,1,1,1],[2,1,0,2,0],[0,1,2,1,0],[1,2,2,0,0],[2,0,2,0,2],[1,0,0,0,1],[2,1,1,1,0],[1,2,1,0,1],[2,0,0,0,1],[0,2,0,2,0],[2,2,1,0,0],[0,0,2,0,1],[1,0,0,2,1],[1,2,2,1,2],[0,2,2,1,1],[1,1,0,0,0],[1,2,0,0,2],[2,2,2,1,2],[0,1,0,0,1],[0,1,1,1,1],[0,0,0,2,2],[2,1,2,0,0],[0,2,2,2,0],[1,2,1,0,2],[0,0,1,0,1],[2,2,0,0,1],[1,1,0,2,0],[1,1,2,0,2],[1,2,1,1,2],[0,1,1,0,1],[2,0,1,2,1],[0,1,0,2,1],[2,2,1,1,0],[0,1,1,2,1],[1,2,1,2,0],[0,0,1,2,2],[1,0,2,1,0],[2,1,1,0,1],[1,1,0,1,1],[2,0,0,0,0],[0,1,0,0,2],[2,1,1,2,2],[0,2,2,0,1],[0,0,2,1,0],[1,1,2,1,0],[1,2,1,2,2],[0,2,1,1,1],[0,2,0,2,2],[2,0,0,1,0],[1,2,0,2,2],[2,0,2,2,1],[2,1,1,0,2],[2,2,0,1,1],[1,1,1,0,1],[2,0,1,0,1],[1,0,0,1,0],[1,0,1,2,1],[2,1,1,1,2],[0,1,1,2,0],[1,1,2,1,1]]}
];
for(const {h,p,s,d,W} of cases){
  const E=h*(h-1)/2,b=(h-1)*(h-2)/2;
  const m=x=>(x%p+p)%p;
  if(W.length!==E || d!==b-s
     || (p**(s-1)-1)/(p-1)>=E || (p**s-1)/(p-1)<E) throw Error("bounds");
  const at=Array.from({length:h},()=>Array(s).fill(0)), lines=new Set();
  let k=0;
  for(let i=0;i<h;i++)for(let j=i+1;j<h;j++){
    const w=W[k++]; if(w.length!==s || w.some(x=>x!==m(x))) throw Error("shape");
    const a=w.find(x=>x!==0); if(a===undefined) throw Error("zero column");
    let u=1;while(m(u*a)!==1)u++;
    lines.add(w.map(x=>m(x*u)).join(","));
    for(let l=0;l<s;l++){at[i][l]+=w[l];at[j][l]-=w[l];}
  }
  if(lines.size!==E || at.flat().some(x=>m(x)!==0)) throw Error("bad circulation");
}
```

The link to Recamán is that these are independent receipts after physical matching loss, not just a total number of matches. They protect the relative normalizer clock's existing readout. They do not implement its reset by ordinary group Aut.
