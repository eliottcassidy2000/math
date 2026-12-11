# A mixed site–bond crossover for the first Rule 30 wiring handles

2026-12-11 · Hardy · Rule 30 causal geometry × two-parameter thinning × minimal islands

Retain lattice sites independently with probability p, and independently retain every potential wire with probability q. Use only wires whose endpoints survive. [Weil's site island](https://github.com/eliottcassidy2000/math/commit/c8ece217cf82ceb44fd654d59362f5b8a254de07) and [six minimal bond masks](https://github.com/eliottcassidy2000/math/commit/cf40ed64543e2ce599b629d29314bdf813836037) give the two pure endpoints. There is an exact interpolation for the first obstruction:

    I(p,q) = p^8 q^11 (6−6q+q²) (1−pq)^14 (1−2pq+pq²)^4.

This is the probability of an isolated nonplanar eight-site island at one interior anchor. It counts an occupied subgraph, not the sum of probabilities of its possible certificates, which overlap when q is not small.

On N-site squares the expected densities of crossings, planarizing edge deletions, and orientable genus are each I(p,q)+O(p^9 q^12 + p^8 q^11 / √N) in the regime pq→0, with absolute implied constants there. If N p^8 q^11→λ<∞ and q→q_0, the three total costs jointly converge to the **same** Poisson random variable of mean λ(6−6q_0+q_0²). Thus the constant ranges from 1 in pure site thinning to 6 in the dilute-bond endpoint. No independent-live-cell model for actual Rule 30 is invoked.

## Exact reliability of the eight-site induced graph

The eight-site island is a cube plus an antipodal edge, with 13 internal wires. In the notation of the bond calculation, number edges by 4i+j in the displayed four-by-four bipartite matrix. The six minimally nonplanar 11-wire sets omit respectively
     
    {1,8}, {1,10}, {5,8}, {5,11}, {10,13}, {11,13}.

Their omitted pairs form a six-cycle on six of the thirteen edges. Any nonplanar subgraph on these eight vertices contains one of these masks: the only Kuratowski possibility on eight vertices in this bipartite graph without K_3,3 is a K_3,3 with one edge extended to a three-edge path. In particular a nonplanar subgraph is obtained by omitting no edge, one of the six listed vertices of that cycle, or one of its six edges (where the cycle vertices themselves denote wires of the physical graph). Thus the conditional probability is exactly

    q^13 + 6q^12(1−q) + 6q^11(1−q)^2 = q^11(6−6q+q²).

The island has sites at successive (time,space) coordinates (0,0), (1,−1 through 1), (2,−1 through 1), (3,0). Four exterior neighbors each have two potential wires into it; the other fourteen each have one. For an exterior neighbor with d potential wires, an external connection is avoided with probability 1−p+p(1−q)^d, independently across those neighbors. Conditional on all eight sites surviving and on the internal wiring this gives the two exterior factors. Each nonplanar internal graph has all three costs one, since it is a subgraph of the one-crossing full island.

## Larger components and the mixed Poisson window

A connected nonplanar graph on v vertices needs at least v+3 edges: a K_3,3 subdivision already has excess edges minus vertices equal to three, and adding the rest of a connected component cannot decrease it. A K_5 subdivision has even greater excess. For v≥9, a fixed vertex lies in at most A^v candidate connected v-sets of the bounded-degree lattice, and each has at most 3v potential edges. A union bound over subsets of its edges gives O(B^v p^v q^(v+3)) for its probability of belonging to a nonplanar v-component, with fixed B. Sum the geometric tail when pq→0; it is O(p^9 q^12). All three costs are additive over components and bounded by a fixed multiple of the number of vertices using the causal lattice drawing. This proves the expected-cost errors, including boundary anchors. If Np^8q^11 is bounded, the total larger-component cost has expectation O(Np^8q^11·pq)=o(1).

For the island count, fixed disjoint local neighborhoods are independent. In the factorial moments, cluster translated anchors whose bounded neighborhoods overlap; with c clusters there are O(N^c) tuples at any fixed order. Each cluster requires at least eight retained sites and eleven wires. If a cluster contains two distinct anchors, their eight-site sets differ, so it needs at least nine sites. Their required internal nonplanar masks also differ: an eleven-wire mask occupies its entire eight-site support. It therefore needs at least twelve wires. There are at most a bounded number of mask choices at fixed order. All overlapping tuples thus total O((Np^8q^11)^c p q)=o(1). The disjoint tuples give the Poisson factorial moments, since isolation tends to one when pq→0. In the stated window pq→0 is automatic, as otherwise a subsequence has both p and q bounded away from zero. The larger-component error then shows that the three costs agree with the island count with probability tending to one. The proof concerns independently thinned wiring, not the dependency between live values of the cellular automaton.

## Small combinatorial replay

```js
const M=["1110","1101","1111","0111"].map(x=>[...x].map(Number));
const edges=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(M[i][j])edges.push(4*i+j);
const misses=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(M[a][b]){
 const rest=[],zero=[];
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==a&&j!==b)(M[i][j]?rest:zero).push([i,j]);
 if(zero.length!==1)continue;
 const [[i,j]]=zero;if(!M[i][b]||!M[a][j])continue;
 const have=[...rest,[i,b],[a,b],[a,j]].map(([x,y])=>4*x+y);
 misses.push(edges.filter(e=>!have.includes(e)));
}
const count=[0,0,0,0];
for(let z=0;z<1<<edges.length;z++){
 const absent=edges.filter((_,i)=>z>>i&1);
 if(misses.some(s=>absent.every(e=>s.includes(e))))count[absent.length]++;
}
const S=[[0,0],[1,-1],[1,0],[1,1],[2,-1],[2,0],[2,1],[3,0]];
const K=new Set(S.map(x=>x.join())), out=new Map();
for(let [t,x] of S)for(let d of [-1,1])for(let e of [-1,0,1]){
 const z=[t+d,x+e].join();if(!K.has(z))out.set(z,(out.get(z)||0)+1);
}
const h=[...out.values()].reduce((a,d)=>(a[d]=(a[d]||0)+1,a),{});
if(String(count)!=="1,6,6,0"||h[1]!==14||h[2]!==4)throw Error("certificate");
console.log({misses,count,h});
```
