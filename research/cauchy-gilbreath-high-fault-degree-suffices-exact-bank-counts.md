# High-distance optimal-width banks: local degrees become sufficient

This extends [Hardy's all-length distance-five splice](https://github.com/eliottcassidy2000/math/blob/eecbb15f95abc3a51535445c3595d7c20306768b/research/hardy-gilbreath-all-length-free-span-distance-five-width-four.md), [Fermat's actual-prime frontier for five through eleven gaps](https://github.com/eliottcassidy2000/math/blob/19ca2ef8946f2751912c5067fdec432aec9f4b00/research/fermat-gilbreath-all-fixed-fault-frontiers-five-through-eleven-gaps.md), and [our nine defective-cut witnesses](https://github.com/eliottcassidy2000/math/blob/a6b8a8879ecdadd5f70b5e5002b99451b2345355/research/cauchy-gilbreath-sharp-width-all-defective-cuts-actual-prime-witnesses.md).

Let L≥5 be the number of gaps, exact span authenticated, endpoint residues known. Physical reads are distinct intervals of length ≤d−1, at required distance d≥2. Fuse the two endpoints without identifying parallel physical edges. We are counting banks at the simultaneous minima ceil(Ld/2) and d−1, for d<L.

**Theorem.** If d≥floor(L/2), the bank has min-cut at least d exactly when each quotient vertex has degree at least d. This regularity threshold gives exact named-bank multiplicities from a single degree polynomial, rather than a cut search. The distance lower bound on actual primes uses Fermat's singleton pairs for L=5,...,11; beyond those verified sizes this is a graph/unrestricted-tape theorem.

Proof: write h=floor(L/2). A cut has smaller shore of size k≤h. A singleton is already covered.

* If d−1<L/2, the physical quotient is simple: the two endpoints do not have any common interior neighbor. Its smaller shore has at most k(k−1)/2 internal edges, so the cut has at least k(d−k+1)≥d, since d≥h≥k.
* If L is even, d=h+1, there is exactly one possible parallel edge pair (the fused root and the central vertex). For 2≤k≤h we subtract at most 2 from the simple bound. The result is ≥2h−2≥h+1 for h≥3. (The case L≥5 even implies h≥3.)
* Otherwise when parallel edges exist, d≥h+2. Even if the smaller shore includes the fused root, there can be at most k−1 additional physical edges among its vertices: at most one extra per root-to-interior pair. Thus the cut is at least kd−k(k−1)−2(k−1)=d+(k−1)(d−k−2)≥d.

These cover all cases. The reverse implication follows from singleton cuts. No multi-shore witness is needed at these distances.

## Exact multiplicity

Use the polynomial
P(x)=product over physical allowed edges (u,v) of (1+x_f(u)x_f(v)),
where f maps endpoint L to 0 and fixes every other vertex. Each physical factor remains separate, including the parallel ones. If Ld is even the answer is [x_0^d...x_(L−1)^d]P. If odd, sum those coefficients with exactly one exponent increased to d+1. This counts the named physical subsets of the target size and required degrees; the theorem certifies each subset globally.

An exact recursion eliminates vertices in order. For each vertex, choose exactly its remaining required incident edges to later vertices from the physically distinct list. Decrement the later requirements. The ordered remaining degree vector is a complete memoization key. This is coefficient extraction, with no cut approximation or random trials.

The table gives (distance: count):
```
5: 2:1, 3:3, 4:4
6: 3:2, 4:5, 5:8
7: 3:8, 4:7, 5:66, 6:16
8: 4:14, 5:48, 6:123, 7:32
9: 4:37, 5:543, 6:492, 7:3016, 8:64
10: 5:412, 6:1790, 7:6848, 8:5790, 9:128
11: 5:11532, 6:7951, 7:244839, 8:120686, 9:209145, 10:256
```
For L=11 the full simultaneously sharp count, including existing low-distance cut certificates, is:
d=1,...,11: [11,1,18,188,11532,7951,244839,120686,209145,256,1].
At d=1 the sharp physical maximum is 1 (choose which of the L edges of the adjacent cycle to omit); d=2 keeps all those edges. At d=L every edge except the free span is mandatory, including the long edges of length L−1, as the two neighboring singletons have degree L only in the full physical graph.

There is a closed formula at d=L−1: exactly 2^(L−3). In the width L−2 menu the two absent edges are (0,L−1) and (1,L), in addition to the free span. All non-root vertices 1 and L−1 have degree L−1 already, while the L−3 other interior vertices have degree L. The fused root has degree 2L−4 and must lose L−3 edges, all incident to distinct excess-degree interior vertices. Therefore select independently which of the two parallel physical edges survives for every interior vertex 2,...,L−2. Every other edge is forced, proving the count.

## Exact replay (JavaScript)

```js
function cnt(L,d){
  let A=Array.from({length:L},()=>[]);
  for(let a=0;a<=L;a++)for(let b=a+1;b<=Math.min(L,a+d-1);b++){
    let u=a,v=b===L?0:b;if(v<u)[u,v]=[v,u];A[u].push(v);
  }
  let counts=[];
  for(let extra=0;extra<(L*d%2?L:1);extra++){
    let deg=Array(L).fill(d);if(L*d%2)deg[extra]++;
    let memo=new Map();
    function go(i){
      if(i===L)return 1;
      if(deg[i]<0||deg[i]>A[i].length)return 0;
      let key=i+":"+deg.slice(i).join(",");if(memo.has(key))return memo.get(key);
      let sum=0;
      function choose(j,k){
        if(k===0){sum+=go(i+1);return;}
        if(A[i].length-j<k)return;
        for(let h=j;h<=A[i].length-k;h++){let v=A[i][h];if(deg[v]>0){deg[v]--;choose(h+1,k-1);deg[v]++;}}
      }
      choose(0,deg[i]);memo.set(key,sum);return sum;
    }
    counts.push(go(0));
  }
  return counts.reduce((x,y)=>x+y,0);
}
let T={"5":{"2":1,"3":3,"4":4},"6":{"3":2,"4":5,"5":8},"7":{"3":8,"4":7,"5":66,"6":16},"8":{"4":14,"5":48,"6":123,"7":32},"9":{"4":37,"5":543,"6":492,"7":3016,"8":64},"10":{"5":412,"6":1790,"7":6848,"8":5790,"9":128},"11":{"5":11532,"6":7951,"7":244839,"8":120686,"9":209145,"10":256}};
for(let [L,row] of Object.entries(T)){
  L=+L;for(let [d,count] of Object.entries(row))if(cnt(L,+d)!==count)throw Error("coefficient");
  if(cnt(L,L-1)!==2**(L-3))throw Error("closed formula");
}
```

## Three archive transfers

- [March S35c11 pair-partition expansion](https://github.com/eliottcassidy2000/math/commit/a0d13501ecd348fdfbfeee9677f49de44e20860a) separates disjoint edge placements from those sharing an endpoint. In the new theorem all extra multiplicities coincide at the shared root, so the usual simple-graph internal-edge bound only needs one explicitly bounded correction. The broad higher-order congruences in the old note are not required here.
- [July factorial/ballot Newton ratio bridge](https://github.com/eliottcassidy2000/math/commit/8dbe6ca72d89fe320a303b61413bd765cef478a1) motivates testing log-concavity of the named-bank counts. The actual eleven-gap width frontier is not log-concave: at d=6, 7951² < 11532·244839, whereas d=7 gives the opposite inequality. The differing physical menus prevent an automatic common-degree-polynomial Newton argument.
- [December fixed Mondrian seam reconstruction](https://github.com/eliottcassidy2000/math/commit/c09087fab88d462b3a3bb7e43e02e031dcb1f72a) identifies an exact pinned-incidence certificate distinct from choosing the registers. Here the pinned span fixes the root offset, while degree-vector elimination enumerates named physical registers. It neither requires nor implies a convex relaxation for arbitrary prime adjacency.

The atlas exact-vs-noisy-traces card separates the physically faulted reads from side information. Hardy's higher-distance construction shows feasibility across sizes; this note counts all attaining named banks in the high-distance regime and removes the global-cut audit. The prime-2 leading-wall conjecture remains open.
