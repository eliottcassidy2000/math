# Four unindexed composite exclusions reach width 61 at the Gilbreath peak

Extend [Euclid's two-check width-275 replay](https://github.com/eliottcassidy2000/math/blob/6bd01ddb8197d7c03e4f73f3acd075d07fe534bb/research/euclid-gilbreath-peak-two-unindexed-composite-checks-width275.md). Keep the P=2909 wheel, the same baseline indexed mod-4 tape, and window [967754,968226]. The following four composite exclusions use no new ranked observations:

| Address | Verified factorization |
|---:|---|
| 14957561 | 3307 × 4523 |
| 14957581 | 3433 × 4357 |
| 14957741 | 3167 × 4723 |
| 14957801 | 3517 × 4253 |

| Exclusions | Peak width | Peak row | Agreement row |
|---|---:|---:|---:|
| None | 2359 | 19 | 139 |
| First two | 275 | 24 | 90 |
| First two and 14957741 | 113 | 18 | 80 |
| First two and 14957801 | 83 | 24 | 80 |
| All four | 61 | 33 | 80 |

This reaches the same width and agreement depth as [the eleven positive prime witnesses](gauss-gilbreath-peak-unindexed-prime-bank-width61.md), from a genuinely different input language. The four-exclusion model has 203,843,174,400 raw paths; the eleven-inclusion model has 713,451,110,400; their intersection has 50,960,793,600. Neither implies the other. These counts count ordered candidate values before folding, not duplicate paths or distinct words afterward. A standard rank DP gives them by replacing OR with integer addition and intersecting the relevant raw-edge predicates. The chronological quartet can be imposed locally; no global increase of the wheel cutoff is required. No optimality of its width cost is claimed.

## Replay

Use setup, halfGaps, make, count, reduce, singleton, foldNFA from [Hadamard's window replay](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js). Modify the candidate-edge condition in make() to require `!(z.composites || []).includes(C[y])` as well as its existing residue test. Remove vertices with no continuation before the structural reduction, using trim() in [the unindexed prime-witness replay](gauss-gilbreath-peak-unindexed-prime-bank-width61.md). Then:

```js
const L=967754,H=968226, z=setup(2909,halfGaps());
const D=[[14957561,3307,4523],[14957581,3433,4357],
         [14957741,3167,4723],[14957801,3517,4253]];
if(D.some(([x,p,q])=>p<=1||q<=1||p*q!==x))throw Error("divisor");
const P=D.map(a=>a[0]);
function bench(composites) {
  let G=reduce(trim(make({...z,composites},L,H)),2),peak=0,at=0;
  for(let t=0;t<=150;t++){
    let w=count(G).width;
    if(w>peak){peak=w;at=t;}
    if(singleton(G))return [peak,at,t];
    G=reduce(foldNFA(G,60000),2);
  }
  throw Error("no singleton");
}
const order=[P.slice(0,2),P.slice(0,3),[P[0],P[1],P[3]],P];
const out=order.map(bench);
if(JSON.stringify(out)!=="[[275,24,90],[113,18,80],[83,24,80],[61,33,80]]")
  throw Error("benchmark");
console.log(out);
```
