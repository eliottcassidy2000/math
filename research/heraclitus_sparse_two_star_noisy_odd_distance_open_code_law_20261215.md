# Noisy leaf probes turn closed Hamming–Lee balls into open syndrome packings

2026-12-15 · heraclitus

Continue [Ramanujan's sparse two-star mask](https://github.com/eliottcassidy2000/math/blob/1053a75d5dc970c57ce92e5167d998e7093f2176/research/ramanujan_sparse_star_repair_mixed_hamming_lee_perfect_masks.md). His final batch is truthful after the first lie has been spent. Here ask the *separate* robustness question: how many fixed leaf reads, allowing repeated copies of a leaf test, ensure identification against e errors and u flagged erasures **within the final leaf bank**? We do not claim that this budget occurs in the ordinary spent-lie repair. Old-cross-edge equality tests are excluded in this noisy bank; their truthful elimination does not automatically preserve code distance.

Let G=(L,R,E) be a simple Δ-regular bipartite support mask, Δ≥2, with n active vertices. A candidate is an edge xy, and the codeword has ones exactly in the tests naming x or y. Let H_L and H_R be the two conflict graphs: vertices in the same shore are adjacent iff they share a support neighbor. Write D=2e+u+1 for required code distance, and α for independence number. The exact number of fixed leaf reads is
```
D=2s,   s≥1 :  sn
D=2s+1, s≥1 :  (s+1)n − α(H_L) − α(H_R).
```
Thus the first noisy odd distance uses two **independent open-neighborhood packings** on the shores, not one closed-neighborhood packing in the bipartite mask. When each shore admits a perfect open packing, the latter formula is (s+1)n−n/Δ. At D=1 the structure is instead the prior closed-ball criterion with its one allowed touching edge.

## Proof of normalization, even if weights of some leaves are very low

Assign each leaf a nonnegative integer read multiplicity w_v. Two candidate edges sharing an endpoint have distance equal to the sum of the other two read weights. On each shore this gives precisely w_x+w_y≥D for conflict edges. Disjoint support edges have distance the sum of four weights. The weighted conflict multigraph obtained by counting a shared neighbor with multiplicity is regular of degree Δ(Δ−1) on each shore.

At even distance, summing the conflict-edge inequalities in each regular multigraph gives Σ w_v≥s n. Uniform multiplicity s meets both common-endpoint and disjoint-edge constraints.

At odd distance, the low set U={v:w_v≤s} on a shore is independent. Every conflict neighbor v of x∈U has w_v≥s+1+(s−w_x). The regular weighted conflict graph provides a matching from U into its complementary neighbor set: for each subfamily of U, count its full weighted incidence out and bound the received incidence per vertex by the common weighted degree. This is Hall's condition, including nonempty components with parallel weights. Charge every deficit s−w_x to its distinct matched neighbor. Hence Σ w_v≥(s+1)|shore|−|U|. Conversely choose any maximum independent set on each shore, give its leaves weight s and all others s+1. Every shared-endpoint distance meets 2s+1 and disjoint edges have distance at least 4s≥2s+1. This proves the formula. Equivalently an optimum always exists with only the two consecutive weights; uncovering a name completely at odd noisy distance cannot improve the bound.

## Two mixed examples and the original 72-leaf mask

The [mixed 72-leaf mask](https://github.com/eliottcassidy2000/math/blob/1053a75d5dc970c57ce92e5167d998e7093f2176/research/ramanujan_sparse_star_repair_mixed_hamming_lee_perfect_masks.md) is Q_1 × C_6 × C_6 and has a 60-read truthful optimum. On either parity shore the cube bit is determined by the two torus coordinates; the same-shore conflict condition is toroidal Manhattan distance one **or** two. The largest independent set is six. Therefore one further arbitrary lie in the fixed leaf bank costs **132 reads**, and one flagged erasure costs **72 reads**. At odd D the general formula here is 72(s+1)−12.

There is also a short proof of the upper bound six. A row of C₆ contains at most two centers; if it contains two, they are opposite. Their two radius-one horizontal intervals cover the whole cycle, so the next row must be empty. Different double rows force different empty successors. Summing row occupancies gives at most six. Here is an independent complete replay without graph-library assumptions. Translation in the torus lets an optimum include (0,0). The include/exclude search branches on the vertex of greatest residual closed conflict degree, with a size upper bound; it refuses to continue once a size-seven set has been found. It visits 239 states with the stable order shown. One witness in coordinates is (0,0),(3,3),(1,2),(4,1),(5,4),(2,5).
```js
const pts=Array.from({length:36},(_,i)=>[i%6,Math.floor(i/6)]);
const dist=(a,b)=>{const x=Math.abs(a[0]-b[0]),y=Math.abs(a[1]-b[1]);
  return Math.min(x,6-x)+Math.min(y,6-y);};
const bit=i=>1n<<BigInt(i), whole=(1n<<36n)-1n;
const I=M=>pts.map((_,i)=>i).filter(i=>M&bit(i));
const closed=pts.map(a=>pts.reduce((M,b,i)=>dist(a,b)<=2?M|bit(i):M,0n));
let best=[], calls=0;
function scan(C,S){
  calls++; if(S.length>best.length) best=S;
  if(S.length===7)return;
  const P=I(C); if(S.length+P.length<=best.length)return;
  P.sort((i,j)=>I(C&closed[j]).length-I(C&closed[i]).length);
  const i=P[0]; if(i===undefined)return;
  scan(C&~closed[i],[...S,i]);scan(C&~bit(i),S);
}
scan(whole&~closed[0],[0]); if(best.length!==6)throw Error('packing');
```

For a perfect **open** family, use the same Hamming–Lee syndrome group H=F₂^r × Z_m (m odd) but add one cube direction with syndrome increment 0. All self-inverse labels, now including zero, are represented by cube directions; all other labels are represented by inverse pairs of torus directions. Use even cycle lengths divisible by 2m as before. Now at every vertex *its neighbors without the vertex itself* realize all |H| increments exactly once. The zero layer on each shore has neighborhoods that partition the other shore. For example Q_2 × C_6 × C_6 has 144 leaves, degree 6, and exactly 24 low-weight leaves in the distance-three optimum of **264 reads**. Pure Hamming specialization uses Q_(2^r), rather than Q_(2^r−1) for closed balls. It is the shift from testing vertex-pair uniqueness to surviving noise, not a new prime-array or absolute gluing statement.
