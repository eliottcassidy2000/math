# Every erasure budget for a conductor with two prime axes

**PROVED (finite observation).** Start with the [registered Weil board](https://github.com/eliottcassidy2000/abstract-structures/blob/30a2fbbb238b54c89405f748f6c0eb985769e3f4/research/grh-prime-power-ray-single-registered-tournament-board.md) and its [exact-conductor cut](https://github.com/eliottcassidy2000/math/blob/60f6dbdf06addc2600905e2f5fdb4c3d2341d54e/research/dirichlet-grh-primitive-port-cycles-and-erasure-threshold.md). The latter gives the first two budgets. This note gives all budgets for two prime axes and separates the graph kernel from the integral image of a cleared projector. The single-grid quantity is a generalized Hamming weight of a product of two single-parity-check codes; see [Wei–Yang](https://doi.org/10.1109/18.259662) for the coding-theory antecedent. This two-axis formula also follows from the parallel [all-axis weighted Ferrers theorem](https://github.com/eliottcassidy2000/math/blob/34db960fc41ec66e7158f1d1f6e42bc805ab6da1/research/dirichlet-primitive-ports-all-erasure-budgets-by-ferrers-shadows.md). The direct proof below works over every field and gives a strict one-edge saving when merging components.

Let the two reduction kernels have sizes u,v and let there be t CRT cosets. Each coset is a u × v board. A retained residue is a signed edge from a row to a column. Pure amplitudes are exactly the flows of zero divergence. Write w(d) for the minimum number of edges supporting a d-dimensional space of such flows on one coset, with w(0)=0. If either axis has size one, the space is zero. Otherwise for 1 ≤ d ≤ (u−1)(v−1),

    w(d) = d + 1 + min { a+b : 1≤a<u, 1≤b<v, ab≥d }.

The minimum for a test guaranteed to leave a nonzero pure amplitude after e adversarial port erasures is

    min_{d_1+...+d_t=e+1} Σ w(d_i),

with each d_i between 0 and (u−1)(v−1); an empty minimum means impossible. This is the existence of a possibly different witness after each erasure, not recovery of a predetermined amplitude. Each coordinate deletion reduces dimension by at most one, and if dimension is at most e, an information set of at most e coordinate evaluations kills the entire space.

**Proof.** On a nonempty bipartite graph the nullity is E−V+C, with V counting incident vertices and C the components. This follows by eliminating a spanning forest, and each non-tree edge gives one integer cycle flow with coefficient 1 on its own edge and 0 on the other non-tree edges. If two components exist on one coset, choose an edge in each, identify the left endpoints and the right endpoints and retain just one copy of the common edge. The result remains simple and fits in the same board: only those two vertices were identified, and all other vertices of the components were disjoint. E,V,C decrease by 1,2,1, so nullity stays fixed and cost drops. In particular every nonempty coset of a minimum-size bank must have connected edge support; a disconnected one could be strictly shortened without reducing the supported dimension. With a+1 rows and b+1 columns, its capacity is at most ab and its edge count at nullity d is d+a+b+1. Conversely take a spanning tree of the complete rectangle and any d unused edges. If a bank had more than d dimensions, deleting a non-tree edge until exactly d remain can only lower the cost. Independent cosets give the displayed minimization.

At q=45, there are two 3 × 4 cosets. The full budget vector for e=0 through 11 is

    4, 6, 8, 9, 11, 12, 16, 18, 20, 21, 23, 24.

The 12 → 16 jump comes from filling one coset to rank six and having to start another cycle. For example no 15-port bank survives six erasures. As a hostile alternative, two separate squares spend eight ports for just two independent tests; a connected 2 × 3 board gives two for six. The disconnected-to-connected move is a cost proof, not a symmetry of the physical residue labels. Exhaustive spanning-forest replay on 70,480 subgraphs of all u × v boards with 2 ≤ u ≤ v ≤ 4 gives the formula in each rank.

**Integral boundary versus integral projector.** The signed graph boundary has primitive image: vectors having zero sum on every component are exactly integer divergences (route them on a spanning tree). Its integer cycle kernel likewise has a basis from the non-tree edges; there is no hidden Smith-depth obstruction in *that* operator. This is precisely where the [third-sheet Latin incidence obstruction](https://github.com/eliottcassidy2000/math/blob/4edb80768067233e5506e9a0c51bfe11097da14e/research/fermat-latin-tournament-gram-blind-smith-depth-and-pressure-return.md) ceases to be analogous. A different operator, the [integer-cleared conductor projector](https://github.com/eliottcassidy2000/math/blob/25ecafafefa98b3e40c4c8a11a0107a10c26e786/research/hardy-dirichlet-grh-native-conductor-smith-normalization.md), really can have nontrivial Smith factors in that kernel. A full-rank sublattice still meets every rational cycle direction after multiplying by its finite index, so that loss does not affect these **support-only** budgets. It matters for a prescribed primitive output, coefficient bound, or modular lift. This does not recover the whole weighted board or isolate a weak individual character, and supplies no positivity estimate for prime weights.

<details><summary>Exact replay (JavaScript)</summary>

```js
let checked=0;
for(let u=2;u<=4;u++) for(let v=u;v<=4;v++){
  const best=Array((u-1)*(v-1)+1).fill(Infinity);
  for(let m=0;m<(1<<(u*v));m++){
    const p=Array.from({length:u+v},(_,i)=>i);
    const root=i=>p[i]===i?i:root(p[i]);
    let e=0,rank=0;
    for(let i=0;i<u*v;i++) if(m>>i&1){
      e++;
      const a=root(Math.floor(i/v)),b=root(u+i%v);
      if(a!==b){p[a]=b;rank++;}
    }
    best[e-rank]=Math.min(best[e-rank],e);checked++;
  }
  for(let d=1;d<best.length;d++){
    let w=Infinity;
    for(let a=1;a<u;a++)for(let b=1;b<v;b++)
      if(a*b>=d) w=Math.min(w,d+a+b+1);
    if(w!==best[d]) throw Error([u,v,d,w,best[d]]);
  }
}
if(checked!==70480) throw Error(checked);
```

</details>
