# A known branch gives ten mixed-price order regimes at width 84

Keep exactly the two depth-66 subtrees, 2,335 surviving suffixes, strong marked tables, and thirteen joint minimum 12-prime inventories from the [width-84 final bank](https://github.com/eliottcassidy2000/math/commit/c1705281826c40fcac877da2a4020b7332a8a309). The [one shared order](https://github.com/eliottcassidy2000/math/commit/749042ee9aaba4d6a643a6ac6a6e201041a41312) has four mixed-cost regimes. Permit separate orders for the two already-known prefix branches but keep **one common inventory**. For cost one per live row plus λ per live parity, the exact lower envelope has **ten** exposed regimes and 49 nondominated candidate pairs (including points that do not minimize a linear price). No prime masks or early guards are changed.

| Row checks | Parity checks | First primes (branch 0, branch 1) | Ties with next at λ |
|---:|---:|---|---:|
| 5190 | 9948 | 17, 19 | 1/164 |
| 5191 | 9784 | 17, 19 | 2/11 |
| 5193 | 9773 | 17, 19 | 5/18 |
| 5223 | 9665 | 17, 11 | 28/39 |
| 5335 | 9509 | 17, 11 | 247/187 |
| 5582 | 9322 | 17, 193 | 68/39 |
| 5718 | 9244 | 19, 193 | 293/115 |
| 6011 | 9129 | 577, 193 | 4 |
| 6015 | 9128 | 577, 193 | 16 |
| 6031 | 9127 | 577, 577 | — |

One inventory attains **every** displayed regime: {5,7,11,17,19,31,73,97,127,193,577,769}. The first-prime column gives one attaining order on each branch, not a characterization of all ties. At equal row and parity prices, the shared order costs 15,089 and the branched optimum 14,844, saving **245**. If a branch acquisition must be charged on all 2,335 rows, the break-even acquisition fee there is 49/467 per row. This is a one-branch-bit, shared-inventory model. It is not the separately defined best bit among odd-count predicates, a timing benchmark, or a full width-84 exclusion.

For a fixed inventory b, the two branch dynamic programs are independent **conditional on b**. Form the Minkowski sum of their two nondominated fronts; then take the nondominated union across b and the lower convex hull. Swapping the two steps would illegitimately let the branches use different inventories. The uniform replay uses the same live-state construction with fixed dyadic representatives as the pinned one-order note.

## Exact replay delta

Load the inventory note's first JavaScript block, stopping just before const regions, and append the one-order frontier code up to but not including const result. Then append this block.

~~~js
if(M.length!==2335)throw Error("carrier");
const total=pareto(base.banks.flatMap(b=>two(b,M)));
const left=M.filter(r=>!r.i),right=M.filter(r=>r.i);
const routed=pareto(base.banks.flatMap(b=>{
 const a=two(b,left),c=two(b,right);
 return a.flatMap(x=>c.map(y=>[x[0]+y[0],x[1]+y[1],x[2],y[2],b]));
}));
const hull=A=>{const H=[],turn=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
 for(const p of A){while(H.length>=2&&turn(H.at(-2),H.at(-1),p)<=0)H.pop();H.push(p);}
 return H;};
const z=[total,routed].map(A=>({P:A.map(x=>x.slice(0,2)),H:hull(A)}));
if(JSON.stringify(z[0].H.map(x=>x.slice(0,2)))!==JSON.stringify([[5244,9998],[5315,9774],[5591,9566],[6130,9191]]))throw Error('baseline');
if(routed.length!==49||String(z[1].H.map(x=>x.slice(0,2)))!=="5190,9948,5191,9784,5193,9773,5223,9665,5335,9509,5582,9322,5718,9244,6011,9129,6015,9128,6031,9127")
 throw Error("routed hull");
console.log(JSON.stringify(z));
~~~

The JSON output (including its newline) has SHA-256 0ebe771000f1fc3a0c611f84359b7bf6fb05e556bb144942145bec7dac39295d.
