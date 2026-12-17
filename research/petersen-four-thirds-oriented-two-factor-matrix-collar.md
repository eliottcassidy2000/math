# The Petersen 4/3 stretch is an edge-by-edge tournament balance

This turns the [63-word two-phase certificate](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md) into a graph identity. It is about the iterated coarse Petersen register, not the 300/601 spherical read/write map.

## The two collars close exactly

At a cubic vertex, the three nonzero even port patterns are indexed by the omitted port. Let a be the port charged by the first round and b the port charged by every later round. Let C1 and C2 count these events on the original cycle word x. A cycle word lights two ports whenever it visits a vertex, so |x| equals its number of active vertices.

For distinct a,b, assign local port labels +1 to a, 0 to b, and −1 to the third port. For a visited vertex the sum on the two used ports is exactly

    1 − 2[omitted port = a] − [omitted port = b].

If a=b the required labels are instead (+2,−1,−1), with +2 on a. They are the unique labels satisfying the three active-pattern equations in either case. Summing over visited vertices gives

    |x| − 2C1(x) − C2(x) = Σ_(e in x) (label at one end of e + label at the other).

In the published Petersen schedule every physical edge has endpoint sum **zero**. The 63 comparisons are all equalities, not just inequalities.

Construct such a cancellation on any cubic graph with a perfect matching M: mark its ports neutral, orient each cycle of the complementary 2-factor, and label the outgoing port +1 and the incoming port −1. First charge the outgoing port; thereafter charge the matching port, transported down the persistent rank-two junction. Every edge now cancels before the cycle word is chosen. The exact section weight at depth r≥1 is

    w_r(x) = 4·3^(r−1)|x| − C2(x).

Indeed w_1=3|x|+2C1=4|x|−C2, and the same rank-two charge pattern yields w_(r+1)=3w_r+2C2. Thus w_r+C2 triples exactly. The upper stretch 4/3 holds at every depth, with equality on precisely the nonzero words that alternate between matching and nonmatching edges. In Petersen such words exist; combining with the published first-round nonlocal lower bound gives the minimax value there. We do not infer a nonlocal minimax lower bound for arbitrary cubic graphs.

## Conversely, all these two-phase certificates are oriented 2-factors

Assume a simple 3-edge-connected cubic graph and the certificate 2C1+C2≤|x| for all cycle words. Every vertex's three labels sum to zero and every edge occurs in half of all cycle words, so the sum of all slacks is zero. Hence every cycle slack vanishes. For an edge uv, deleting it leaves two edge-disjoint u–v paths, by edge connectivity. Their two cycles with uv and their union all have weight zero; subtracting yields twice the weight of uv, so that edge weight is itself zero. Thus (+2,−1,−1) cannot occur, because there is no −2 port elsewhere. Neutral ports must pair with neutral ports and give a perfect matching. All other edges pair +1 to −1 and give oriented 2-factor cycles. Conversely these choices work, as above.

Petersen has six perfect matchings, each with two complementary pentagons, so 6·2²=24 two-phase edge-cancelling schedules. The replay checks all 24, and gives six schedules on K4 from its three perfect matchings. The numerical value is not restricted to a Moore graph's radius-two geometry. The degree-two comparison is sharper than the size comparison: an active degree-two junction has only one nonzero even port pattern, so its shortest arc can be chosen linearly, with no rank-two collar to pay. If it is obtained by only subdividing edges, the obvious linear lift is exactly length-optimal.

## Where this attaches to the old matrix work

- [Binary squares as pairs of tilings](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/SQUARE_AND_PRODUCT.md) and the [lost-middle-seam product](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/lagrange_tournament_tiling_alignment_tensor_polytope_20261212.md) insist that the same intermediate index be used in multiplication. Here a vertex is a marked transitive three-port tournament, and its label vector is its outdegree vector minus one. If P is the permutation matrix pairing physical ports across the edges, the precise gluing condition is Pℓ=−ℓ over the integers. Quotienting the two triangular views independently preserves the multiset {−1,0,+1} but need not preserve this equation. It is the same type of index-alignment issue as XPY; it is not an identification with the matrix multiplication tensor.
- The [common/right collar](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/01-canon/theorems/THM-2825-nearest-half-step-common-right-collar-and-semantic-parity-boundary.md) separated geometric matching from the sign read across it. Here the neutral matching selects the collar, and the oriented cycles specify its matched sign. Checking just one side, or reducing the two signs modulo 2, hides the debt.
- The archived [9/4 growth lemma](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md) conjugates the shifted tripling b↦3b+a−1 by adding (a−1)/2. Here the exact conjugacy is w↦w+C2 for w↦3w+2C2, with C2 an actual named seam read. That is a shared affine identity, not an equality of exponents or a matrix multiplication complexity result. The [completed-square 9/4 of cubic Moore adjacency](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/mixed_moore_four_state_tiles_20261127/README.md) is a separate spectral equality. The new stretch proof uses cubic incidence and an oriented matching complement, not that spectral value.

```js
function check(E,n){
const I=Array.from({length:n},()=>[]);for(let j=0;j<E.length;j++)for(const v of E[j])I[v].push(j);
let matching=0,schedules=0,total=0;
for(let z=0;z<2**E.length;z++){
 if(!I.every(L=>L.filter(e=>z>>e&1).length===1))continue;
 matching++;const links=I.map(L=>L.filter(e=>!(z>>e&1)));let dirs=[],seen=new Set();
 for(let v=0;v<n;v++)if(!seen.has(v)){let x=v,p=-1,c=[];do{seen.add(x);const e=links[x].find(e=>e!==p);c.push([x,e]);x=E[e][0]^E[e][1]^x;p=e;}while(x!==v);dirs.push(c);}
 for(let s=0;s<2**dirs.length;s++){
  const A=new Int8Array(n),B=new Int8Array(n);I.forEach((L,i)=>B[i]=L.find(e=>z>>e&1));
  dirs.forEach((c,j)=>c.forEach(([v,e],i)=>A[v]=(s>>j&1)?c[(i+c.length-1)%c.length][1]:e));
  for(let x=1;x<2**E.length;x++){
   const k=I.map(L=>L.filter(e=>x>>e&1));if(k.some(t=>t.length&1))continue;
   const w=k.filter(t=>t.length).length, c1=k.filter((t,i)=>t.length&&!t.includes(A[i])).length,c2=k.filter((t,i)=>t.length&&!t.includes(B[i])).length;
   if(2*c1+c2!==w)throw Error('seam');total++;
  }schedules++;
 }
}
return {matching,schedules,total};}
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j]))E.push([i,j]);
console.log(check(E,10),check([[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],4));
```
