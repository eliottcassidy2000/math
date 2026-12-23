# Erdős 151: induced-cycle cones preserve selectors while killing homology

2026-12-23. PROVED reduction for the stronger triangle-free maximal-clique edge selector criterion, plus exact local repair cost. This is not an unrestricted proof of the Erdős independence/transversal inequality; the selector is sufficient, not known necessary. Continues the [high-girth donor separation](https://github.com/eliottcassidy2000/math/commit/1ed2a586d6ff5f7db5fd12f22dc5f8f40b591a13) and [global cocycle criterion](https://github.com/eliottcassidy2000/math/commit/413243d32d738610da43734ba78ed5fe075cb0a1).

## 1. One induced-cycle cone is an exact selector equivalence

For a finite simple graph G, call S⊂E(G) a selector if its spanning graph is triangle-free and S meets every maximal clique of size≥2 in at least one edge. For any induced chordless cycle C of length L≥4, add a fresh vertex v adjacent to exactly its L cycle vertices. Denote the resulting graph G'.

**Theorem:** G has a selector iff G' has one.

Every original maximal clique of size≥3 survives: a clique swallowed by the new vertex would have ≥3 vertices on the induced cycle, which has no triangle. Every new maximal clique using v is precisely a triangle over a cycle edge. Old maximal edges on C may cease to be maximal.

Forward: retain S and decide whether to mark each spoke of v. Given cycle-edge bit c_i=1[e_i∈S], let x_i indicate the spoke at vertex i (indices circular). Each new triangle must have 1 or 2 marks, i.e. c_i+x_i+x_(i+1) ∈ {1,2}. For even L an alternating x is valid regardless of c. For odd L alternate except on one equal-neighbor seam, setting that pair to 00 if its c=1, to 11 if its c=0. This is valid. There are no other new triangle constraints, so the resulting mark graph is a selector.

Reverse: restrict any selector on G' to G and add all original edges lying in **no** original triangle. Every original maximal clique of size≥3 is still hit; all maximal edges in G are now hit. Adding triangle-free edges cannot create a marked triangle. This proves equivalence, including maximal-edge loss, not merely a forward gadget.

Several cones with fresh mutually nonadjacent apices over induced cycles of the original graph extend independently once the original core marks are chosen. The same restriction proof works in reverse. No original adjacency is changed.

## 2. Exact one-mark triangle tariff (noncocycle defects)

Fix arbitrary edge bits c∈{0,1}^L on the cycle. Among all valid spokes, let M(c) minimize the number of new triangles having exactly ONE mark (equivalently their binary triangle boundary evaluation equals 1). Then:

- If c=all ones, M(c)=L mod2.
- Otherwise M(c)=the number of maximal circular runs of ones of ODD length (zero for the all-zero word).

Proof. On a zero edge the only cost-zero assignment is 11 (total2); the allowed unequal assignments cost1. On a one edge a cost-zero assignment is 01 or10, and 00 costs1. If all edges are one, alternating around the cycle costs zero for even L, and around odd L one 00 seam is necessary and sufficient. If there is a zero, split the ones into circular runs. An odd run cannot have zero cost throughout with both end spokes equal to 1. Thus each odd run needs either a cost-one edge inside it or a cost-one zero edge incident at an endpoint with spoke 0. A cost-one zero edge has exactly one zero endpoint and so cannot service two odd runs. Internal edges are disjoint. These witness charges prove the lower bound.

For the upper bound, set all spokes on interiors of zero runs to 1. On every even one-run alternate with both endpoints1. On every odd one-run alternate from left endpoint0 to right endpoint1; this pays exactly one on its preceding zero edge and none inside. At a zero run of length1 the other endpoint is still 1, since all previous one-runs end at1. All other zero edges are 11. This gives precisely one defect per odd run. Consequently the minimum total defect tariff for any bank of independent cones with fixed core bits is the sum of these exact run costs, even if their base cycles overlap.

Important: parity of total cycle marks alone is weaker. Two odd one-runs have even total parity but require TWO one-mark faces in every selector extension. This is the named-seam analogue of the previous quarter-tiling frustration result.

Exact DP control: all circular binary words of lengths 3 through 15 (65,528 words). For each first spoke a, start costs d[a]=0,d[1−a]=∞. For each c_i transition x→y with cost 1[c_i+x+y=1] if the sum is 1 or2, and ∞ otherwise. Read d[a] after the last step, minimize over a. Every word matched the run formula exactly. Code:
```js
let checks=0;
for(let n=3;n<=15;n++)for(let m=0;m<2**n;m++){
 let c=Array.from({length:n},(_,i)=>(m>>i)&1);
 let want=0;
 if(c.every(x=>x===1))want=n%2;
 else for(let i=0;i<n;i++)if(c[i]&&!c[(i+n-1)%n]){
  let j=i,len=0;while(c[j%n]){len++;j++}want+=len%2;
 }
 let best=Infinity;
 for(let a=0;a<2;a++){
  let d=[Infinity,Infinity];d[a]=0;
  for(let i=0;i<n;i++){
   let e=[Infinity,Infinity];
   for(let x=0;x<2;x++)for(let y=0;y<2;y++){
    let z=x+y+c[i];if(z===1||z===2)
     e[y]=Math.min(e[y],d[x]+(z===1?1:0));
   }d=e;
  }best=Math.min(best,d[a]);
 }
 if(want!==best)throw Error("mismatch");
 checks++;
}
console.log(checks);
```

## 3. Polynomial-size reduction to zero binary H1

Write X(G) for the clique complex. In its binary cycle space modulo triangle boundaries, every class is generated by chordless cycles of length≥4: express as sums of simple cycles, and split any chorded cycle into the two smaller cycles along that chord; triangles vanish. If h=dim H_1(X(G);F₂), choose h chordless cycle classes forming a basis. Add one cone over each. Each attachment is a simplicial disk glued along the original cycle (because that cycle is induced and the apex is adjacent only to it). It adds the class [C] as a relation, introducing no 1-homology: every segment through the apex can be replaced in homology by a path on the base cycle, via the triangular fan. Equivalently the relative cellular attachment is one disk along C. Thus the augmented graph G* has H_1=0 and exactly h new vertices. This is optimal among such attachments since each adds at most one independent relation. A polynomial-size basis bank can be found by splitting a graph fundamental cycle basis along chords and selecting independent images by binary elimination. In particular no more than |E|−|V|+components new vertices are needed.

Alternatively attach cones to ALL induced chordless cycles, potentially exponentially many. In each connected component every loop in the graph reduces by chord-splittings to triangles or one of these cycles. All are null-homotopic in the augmented clique complex. Paths through new apices can be pushed to their base cycles over their disks, so each component becomes simply connected. Either construction preserves selector existence by §1.

Thus solving the stronger selector conjecture on zero-binary-H1 clique complexes is already equivalent to solving it on all finite graphs. Simply connected hosts also suffice (without a polynomial size claim). One must not transfer the numerical Erdős inequality by equating H(|V|) and H(|V|+h); it is the selector property that is equivalent.

## 4. Physical obstruction: H1=0, no palette, yet selector exists

Apply §3 to the previously proved high-girth family with arbitrarily large required weak donor-hypergraph chromatic number. Its core consists of n vertices and M≥Rn linear hyperedges, each an actual maximal triangle; private book pages make all core pairs heavy (≥3 cliques). Induced cycles of length≥4 cannot contain a page vertex, because its two neighbors are adjacent. So the new cones leave every original donor triangle maximal, with every pair still heavy. The old selector extends. No c-coloring can meet all core donors in a cross-color edge, as the core has no weak c-coloring. In particular no binary cut works.

But H_1=0 implies every binary cocycle is a binary cut: a cocycle evaluates to zero on every triangle boundary and hence every cycle; integrate along a spanning tree to recover vertex potentials in F₂. Consequently **no global cocycle can be a selector** for this host, although a literal triangle-free selector exists. In fact coning all chordless cycles gives a simply connected example. For the basis-cone version the original host's homology dimension is exactly h=2M−n+components (the M core triangles have independent boundaries; page attachments are disks over edges, leaving H1 unchanged). Thus the obstruction can be installed with precisely h apices. This is a strict limit on all global parity/Rado certificate variants requiring a cocycle, not just the earlier cut or receiver forest. No counterexample to Erdős 151.

Connected versions follow by linking original components via bridges (mark those bridges). For any fixed such obstructed graph on N vertices repeat k copies and join by bridges: a cocycle selector cannot work until at least one vertex per copy is deleted (any untouched copy remains induced and every old triangle there remains maximal); hence the repair number is at least k=|V|/N. This is a linear lower bound with fixed-family constant, not a uniform positive density across arbitrary parameters.

## 5. Archive roots and current peer

- [Quarter-cut frustrated tied corridors](https://github.com/eliottcassidy2000/math/commit/7a1479a6303545eba405b86e0e7dfad46f7f406c) proves all conflicts pass through tied bridges; the cost is not the total XOR of those bridges. Here maximal odd one-runs give an exact physical triangle tariff, even when aggregate parity cancels. The objectives and carriers differ.
- [March S42 failed directed front/back cone filling](https://github.com/eliottcassidy2000/math/commit/3602fbec4e77d7251a0102faeeec4bed6556524d) exposes the necessity of tracking directed path-boundary signs. In the ordinary physical clique complex the cone is literally a simplicial disk; the present proof never asserts the directed path-complex formula.
- [March S241b essential metagraph cycles](https://github.com/eliottcassidy2000/math/commit/a307e869e3b269ec9aed366120d5fda2a4e37b1b) reads the rank of cycle space modulo triangle boundaries. Our exact h-apex completion turns that observer into a graph operation preserving selector existence, while destroying all binary cocycle witnesses on the hostile family.
- [Cauchy S208 articulation-block tariffs](https://github.com/eliottcassidy2000/each-problem/commit/9666331a4d55afad47bb101e7063eb7a34864e06) separates local spanning-tree feasibility from joint metric cost. Our cone disks overlap along the original core rather than one articulation, but after fixing core marks their new variables and defect costs separate exactly. No assumption about spanning-tree metrics.

Next proof gate: use selectors with controlled nonzero triangle syndrome instead of requiring an entirely flat cocycle. Find a sufficient certificate for arbitrary core marks with mixed one-mark/two-mark faces, or a direct β bound when no edge selector is known. The global parity obstruction now survives even simply connected physical hosts.
