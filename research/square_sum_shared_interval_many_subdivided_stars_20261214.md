# Many free-center subdivided stars can share the same optimal square-sum interval

For the disjoint union of k induced subdivided stars with at most r arms each, where the largest star has r arms, the least common label height satisfies
```
r²+2r−2 ≤ H ≤ r² + O(r² (k/log log r)^(1/3))
                  whenever k=o(log log r).
```
In particular any fixed number of stars can share the same asymptotic height r², rather than spending one interval per star. Distinct components may reuse a *root index*; their actual vertex labels must remain distinct. The proof extends the [free-center local average and private-gap construction](https://github.com/eliottcassidy2000/math/blob/df1ce84961d2e01b9056bb59086d180a323cc1d3/research/square_sum_subdivided_star_free_center_sharp_constant_one_20261214.md) and its [quantitative version](https://github.com/eliottcassidy2000/math/blob/ede3552dee031872dc2fc7b476040bb35318d8f6/research/square_sum_free_center_star_loglog_rate_20261214.md). The added issue is to exclude cross-component port–leaf incidences without separating the root intervals.

## A common gap bank and a common class for all centers

Let M be a large root cutoff, z=floor(log log M), ε=(k/z)^(1/3), δ=ε²/4, and choose P prime with 3/ε<P<6/ε. Take y=floor(log M/16), let L be the odd primorial through y, and prescribe the **same** residue C₀ modulo L for every center, with 2C₀ nonsquare at every prime dividing L. The set of allowed centers C≤δM² has J=δM²/L+O(1) elements and L≤M^(1/4).

Use the moving-window rough bank of the quantitative result: for all but O(M/z) roots in [εM,M] not divisible by P, select h_t=Pq_t with primes Q≤q_t≤2Q, Q=exp(log M/(100z)), and 2t+h_t free of primes up to R=ceil(4PQ/ε). Its proof is uniform here, because ε⁻¹≤z^(1/3), P=O(z^(1/3)), R/Q=O(z^(2/3)), and the initial sieve includes P. Write B_t=h_t(2t+h_t). Since R≫y and q_t>y, B_t is a unit at every p|L except P, and B_t=0 modulo P. This single bank is chosen before sampling any center. An arm at t and center C_i uses port t²−C_i and leaf C_i+B_t. Each individual chart has the private gap property.

## Cross incidences are sparse under center averaging

Sample 2k centers independently from the allowed class, conditioning on all center separations exceeding M^(3/2). The conditioning costs a factor 1+o(1) in any nonnegative average: each sampled pair violates separation with probability O(M^(−1/2)/δ+1/J), and k≤z. Before conditioning, both the sum and the difference of two independent centers have point probabilities at most 1/J. So does twice a single center.

- **Port–port edges, including within a chart.** The equation is a²+b²−c²=C_i+C_j. Each local count at p|L is p(p−1), as the right side is 2C₀ modulo p. The possible triples in [1,M]²×[1,2M] respecting these congruences number O((M³/L)∏_{p|L}(1−1/p)), by counting each CRT residue in the box. Multiply by O(1/J) to bound the expected conflicts of a named pair of charts, or inside one chart, by O(M/(δ z)).
- **Port–leaf edges across distinct charts.** For any fixed leaf index t, the equation is (c−v)(c+v)=C_j−C_i+B_t, for root v in chart i and leaf in chart j. At odd p|L other than P, the local count for (v,c) is p−1, because B_t is a unit there. At P the count is 2P−1. Thus the pair count in the physical box [1,M]×[1,2M] is O((M²/L)∏_{p|L}(1−1/p)); omitting the single guard from the product and inserting its zero-fiber factor costs only an absolute constant. Summing over t and multiplying by O(1/J) gives again O(M/(δ z)) expected conflicts per ordered pair of charts. This is the extra gain: *cross* incidences use the nonzero fibers of a binary difference of squares, whereas port–port incidences use a ternary count.
- **Other contacts and equality.** Modulo P all centers and leaves equal C₀, so no two have a square sum, and none equals a port since this would require t²≡2C₀. Centers cannot coincide with leaves from a different chart, and leaves from distinct charts cannot coincide, because B_t=O(PQM)=o(M^(3/2)). A repeated port label across distinct charts, or a port meeting a foreign center, is a difference of squares equal to the fixed nonzero C_i−C_j up to sign. Such pairs number O_α(M^α) per chart pair for any α>0 by the divisor bound. Within one chart all labels are distinct by the private gap condition and the guard.

Count every conflict against both incident arms when appropriate. Under a suitable sample the total marked arm loss is O(k² M/(δ z))+O(k² M^α). Discard all but k of the charts having lowest marked loss. Each retained chart loses at most O(kM/(δ z))+O(k M^α) arms: at least half the charts have loss bounded by twice the mean. This remains a valid upper bound if conflicts with discarded charts are ignored. Delete marked arms, keeping every other physical incidence. Combined with the root truncation and excluded multiples of P, this leaves at least M−O(M(k/z)^(1/3)) arms per chart. All labels are positive and ≤M² for large M; center and leaf labels are at most δM²+o(M²). Choose M=r+O(r(k/log log r)^(1/3)) with a sufficiently large positive correction, then trim arms as needed.

The lower bound comes from the largest component alone: any center C has first possible port root b=floor(√C)+1≥2, so its r-th distinct port is at least (b+r−1)²−(b²−1)≥r²+2r−2. No statement is made here for connecting these components by additional edges or for general forests.

## Finite incidence example

The following two-center fixture omits the analytic average and explicitly drops conflicting arms. It checks all label collisions and edges, and exhibits 207 reused root indices without any shared vertex label.

```js
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
const M=5000,P=5,Q=7,R=400,C=[1,600001];
const z=Array.from({length:R},(_,i)=>i+1).filter(prime);
const sq=v=>v>=0&&Number.isInteger(Math.sqrt(v));
const A=C.map(c=>[c,-1]),roots=[new Set(),new Set()];
for(let i=0;i<2;i++)for(let t=1750;t<=M;t+=7)if(t%P){
 const h=[35,55,65].find(h=>z.every(p=>(2*t+h)%p));
 if(!h)continue;
 const a=t*t-C[i],b=C[i]+h*(2*t+h);
 if(A.some(([v],j)=>v===a||v===b||sq(v+b)||(j!==i&&sq(v+a))))continue;
 const j=A.length;
 A.push([a,i],[b,j]);roots[i].add(t);
}
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(sq(A[i][0]+A[j][0])!==(A[i][1]===j))throw Error([i,j]);
if(Math.max(...A.map(([a])=>a))>M*M||A.some(([a])=>a<=0)||new Set(A.map(([a])=>a)).size!==A.length)throw Error("labels");
const sizes=[roots[0].size,roots[1].size,[...roots[0]].filter(t=>roots[1].has(t)).length];
if(sizes.join()!=="213,207,207")throw Error("fixture");
```
