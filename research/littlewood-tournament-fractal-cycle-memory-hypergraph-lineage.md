# Tournament blow-ups have a cycle-memory split, but orientation changes the symmetry gate

The [spherical recursion](https://github.com/eliottcassidy2000/math/blob/767a6d5af00bf7f60bd2a4ad56bda06191dc23b5/research/littlewood-golden-geodesic-recursive-marked-refinement-split.md) splits refined edge circulations into old state plus local detail and preserves the sheet bit. Tournament substitution has an exact counterpart: it preserves **all of degree-one homology**, not just a selected bit, and each new circulation generator has a filling supported on at most two fibers. In higher dimensions the analogy breaks in a useful way: repeating the same directed triangle creates new homology, rather than just subdividing the old carrier.

## What has to be retained

Take a tournament T with m≥2 coarse vertices. Replace v by a nonempty tournament T_v, with k_v vertices, and orient every cross-fiber comparison as in T. Write T′ for this lexicographic substitution and N=Σ k_v. Let X(T) have as faces the transitive subsets, including the empty face. It is the independence complex of the **cyclic-triple hypergraph on tournament vertices**, since all nontransitive subtournaments have a cyclic triple. It is not the independence complex of the **conflict graph on odd cycles**, and no identification with GLMY path homology is used. A set in T′ is a face exactly when its occupied fibers form a face of X(T) and its footprint inside each fiber is transitive. This is the substitution complex of [Agarwal et al., §6.2](https://eprints.whiterose.ac.uk/id/eprint/227240/1/steenrod-polyhedral-products-accepted.pdf#page=14). For the published cyclic-triple realization theorem underlying the archive's modular-tree dictionary, see [Boussaïri–Chergui–Ille–Zaidi](https://arxiv.org/abs/1805.04607).

This distinction matters: forgetting the fiber names or flattening the hypergraph to pair counts need not retain which triangles are forbidden, which faces are actually filled, or which higher cells meet. Projection p:X(T′)→X(T) collapses each fiber; its map on a simplex with repeated projected vertices is zero in positive chain degree.

## Degree-one memory and a two-fiber filling basis

Choose one anchor a_v in each fiber and include the coarse complex by these anchors, s:X(T)→X(T′). Since ps=1, a fine edge circulation c splits uniquely as s(pc) plus a circulation in ker p. This is a binary split, and the following concrete basis and fillings also work with consistently oriented integral chains.

Use a coarse spanning tree on the anchors, extended by the edges from each anchor to all other vertices of its fiber. Every other edge yields a fundamental circulation. For a non-anchor cross edge xy, subtract the anchor lift of its coarse fundamental circulation (zero if the projected edge lies in the coarse tree). This leaves the rectangle x−y−a_w−a_v−x, omitting repeated corners. Its diagonal cuts it into at most two transitive triangles: any triple with two vertices in one fiber and the other in a different fiber is transitive. For a non-tree edge wholly in a fiber, its fundamental circulation is the triangle with that fiber's anchor. If the triangle is cyclic, cone its three sides to any outside anchor, giving three transitive triangles. Thus all residual basis generators are genuine boundaries, each filled in at most two marked fibers. The fundamental-cycle change of basis is triangular with unit diagonal, so the detail rank is exactly
```
binom(N−1,2) − binom(m−1,2)
 = Σ_v binom(k_v−1,2) + Σ_(v<w)(k_v k_w−1).
```
Consequently p induces an integral H₁ isomorphism. The dual lift p* preserves **every** coarse H¹ functional, the exact counterpart of the spherical sheet-change bit; none can distinguish a fine cycle from its coarse-only replacement. This does not say that all fillings split independently or that higher homology is preserved.

## Symmetry: the reverse arrow is important

Here p is visible already from the fiber labels and has no midpoint problem. It is the **coarse-to-fine section**, not the collapse p, that must choose or average positions inside a fiber. A fiber-supported equivariant section on binary chains exists exactly when the stabilizer of each coarse vertex has an odd orbit in that fiber. Necessity is the augmentation-one condition on an invariant binary vector. Conversely choose one odd orbit per orbit representative, transport it to all corresponding fibers, and lift a coarse face by multiplying its vertex lifts, taking one representative per fiber in each term. Its boundary is the lift of the boundary by augmentation one. This also gives the chain splitting for any fixed equivariant augmentation-one choices.

For **every genuine tournament automorphism group** the obstruction is absent: an involution would interchange the ends of some arc, so by Cauchy's theorem the automorphism group has odd order. This applies to the subgroup preserving any marked partition. Thus even-sized tournament fibers do not by themselves force loss of genuine directed symmetry. If one keeps only comparisons up to converse, the distinction returns. Take a transitive coarse triple 0→1→2 (also 0→2), replacing each vertex by an ordered two-point fiber. The simultaneous reversal (i,b)↦(2−i,1−b) preserves the transitive-face shadow and fixes the middle coarse vertex while swapping both its ports. No invariant binary chain projects to that middle vertex, even if sections are allowed to be nonlocal. This is the honest counterpart of the spherical seam swap. When all fiber sizes are odd the sum of **all** vertices in each fiber is a canonical lift even under such an enlarged symmetry group, and these lifts compose through successive odd substitutions.

## The higher recursive modes live on the links

Use augmented chains graded by the number of vertices; the empty face is in degree zero. In each fiber choose a degree-one section of augmentation (an anchor, or the canonical odd-fiber lift). Split its augmented complex into the two-term anchor/empty complex and the reduced part D_v, which at degree one is the augmentation kernel and at higher degrees is the full chain group. Expanding fine faces fiber by fiber gives a direct sum over coarse faces I: the summand for I is the tensor product of the D_v for v∈I and augmented chains of link_X(T)(I), still in vertex-count grading. Indeed I names the factors that use a reduced chain, and any additional anchor factors must form a face of its link. The boundary never changes the set of reduced factors. The I=∅ summand is the old complex; the other summands keep the exact marked link, not just its number of neighbors. Over a field this gives:
```
H̃_n(X(T′)) =
  ⊕_(I∈X(T))  ⊕_(a+Σ b_v+|I|=n)
      H̃_a(link_X(T)(I)) ⊗ (⊗_(v∈I) H̃_b_v(X(T_v))).
```
The chain splitting works integrally with choices; the displayed homology formula without Tor is asserted over a field, or here for the torsion-free recursive example. Use H̃_−1({∅}) of rank one. This is an additive statement with a named coarse section, not a claim that all attaching or cup-product data are encoded by Betti numbers. It complements the general topological substitution decomposition in the cited §6.2.

**Self-similar directed triangles.** Begin with T_0 a point and define T_(d+1) as a directed C₃ whose three fibers are T_d. The macro complex is a triangle boundary, each vertex link is two points, and each edge link is {∅}. If B_d(t) records reduced integral Betti numbers, the groups are free by induction and
```
B_0=0;   B_(d+1)=t(1+3B_d+3B_d²).
```
So next to the permanent H₁ bit, nine vertices give t+3t²+3t³; 27 give t+3t²+12t³+27t⁴+45t⁵+54t⁶+27t⁷. In general the top degree is 2^d−1 with multiplicity 3^(2^(d−1)−1) for d≥1. The 3→9 step has 27 extra edge circulations and the 9→27 step has 297, all boundaries as degree-one cycles, even while higher modes grow. These are counts for transitive-face homology, not path homology or the spherical paper's noise thresholds. If all children are transitive, all reduced child complexes have zero homology and this higher-growth effect disappears.

## Historical hypergraph trail: what transfers and what does not

| Archive session | What it contributes here |
|---|---|
| March [uniform hypergraph census](https://github.com/eliottcassidy2000/math/blob/8c33d8d9df1f5629767ef4dbc23d0d58fb629c40/04-computation/b_3uniform_v2.txt) | The actual triples are objects worth counting before any shadow is taken. Keep this separate from a census of realizable tournament triple families. |
| Mar. 14 [simplex–cuboid packing hierarchy](https://github.com/eliottcassidy2000/math/blob/8923833453a2da383e9af0d9a5a8aa69de002f57/04-computation/packing_hierarchy.py) | Factoring blocks already worked for the conflict graph of odd cycles. That carrier counts disjoint cycles; it is not the transitive-face complex used here. |
| Apr. 17 [transitive-face exploration](https://github.com/eliottcassidy2000/math/blob/8923833453a2da383e9af0d9a5a8aa69de002f57/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) | Early search for dimension and Euler data from transitive faces. Its proposed seesaw/path-complex identification isn't used here; in fact the nine-vertex example has both H₁ and H₃ for the transitive-face complex. |
| May 17 [five fugacities](https://github.com/eliottcassidy2000/math/blob/8923833453a2da383e9af0d9a5a8aa69de002f57/07-reflections/fugacity-axis-five-points.md) | Independent sets of the *cycle conflict graph* give another topology. Our recursion is a reminder to distinguish face-size counts and Betti numbers, and to declare the vertex set before interpreting either. |
| June 24 [endpoint-owner hypergraph lineage](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/poke-forum/posts/20260624-172000Z-lrc14-holistic-lineage-synthesis/post.md) | Keep the actual common endpoint and owner before a coarse comparison. In a substitution the analogue is the named support I and its link, not merely a pairwise arrow. |
| July 25 [canonical blocker handoffs](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/01-canon/theorems/THM-2305-canonical-blocker-word-handoff-hypergraph.md) | Compatible pairs need not compose on the same witness. The two-fiber fills here work because the shared charts come from literal uniform cross-arcs. |
| Aug. 15 [mixed-order U-spine](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/07-reflections/u-spine-mixed-order-rank-break-hypergraph-and-harmonic-boundary-codex-20260815.md) | Equal rank can arise from disjoint divisor layers; record which layer or fiber generated it. Here the direct sum is indexed by actual coarse faces, not a rank total. |
| Sept. 1 [endpoint-595 staged compression](https://github.com/eliottcassidy2000/math/blob/f9d08f0980049bf06e1072c6ad3ccee5a5265197/01-canon/theorems/THM-4307-lrc14-endpoint-595-support-threshold-residual-hypergraph-compression.md) | A compressed cover needs a residual hypergraph audit. The analogue here is the ker p list and its explicit local fillings, not inference from equal coarse counts. |
| Oct. 26 [modular realization of cyclic triples](https://github.com/eliottcassidy2000/math/blob/62430ddb33e685494ae50f00d05e24c837bb3e02/01-canon/theorems/THM-4803-intransitivity-is-the-relation-modulo-its-modular-tree-and-a000568-from-the-prime-cycle-index-census.md) | Supplies the actual recursive hierarchy for directed comparison data. The present result is a homological splitting on that hierarchy, not a new A000568 census. |
| Nov. 13 [marked root-child programs](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/symmetry_port_return_20261113/history/MARKED_HYPERGRAPH.md) and [colored observer fibers](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/session292_triple_bridges_20261113/triples/COLORED_FIBERS.md) | A birth or boundary observer sees named port stars and cross-color arcs. Such extra marks can select positions in a fiber; the unmarked projection itself cannot recover those comparisons. |
| Dec. 4 [split catalog](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/tournament_split_catalog_clan_readouts_20261204/README.md) | This construction is *module substitution*. A ruptured interface violates uniform cross-arcs and the two-fiber filling proof no longer applies. |
| Dec. 10 [correlated cycle-triple readout](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/chan_pak_triangle_hypergraph_log_factorial_copy_bound_20261210.md) and [two tournament topologies](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/05-knowledge/results/nim39_fraction_dynamics_20261210/TOURNAMENT-TOPOLOGY.md) | Correlated reads can reconstruct the hypergraph; one- and two-index summaries alone need not, and triangle-generated opens and strong-component opens are different shadows. |
| Dec. 12 [weighted cyclic three-block Laplacian](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/05-knowledge/results/ramanujan_cyclic_three_transitive_blocks_laplacian_two_moment_rigidity_20261212.md) | Transitive children can retain sizes and spectra even though the higher homology here sees no new child modes. These are genuinely different registers. |
| Dec. 13 [intrinsic pivot and mixed link](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/tournament_intrinsic_pivot_alexander_slice_20261213.md) | The topology may live in a *marked link slice* rather than in the raw complex. Here links specify how each set of child deviations can attach. |
| Dec. 17 [Pasch trade on nine actual tournament charts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/750a33795a1fd207848d5714ceb5472013630058/research/gauss-nine-chart-pasch-trade-in-actual-tournament-cycles.md) | A selected bank of cyclic faces can change integral torsion while preserving every named pair count. It is a different complex from X(T), whose **forbidden** faces are all cyclic triples; the difference is why the marks matter. |

As an arithmetic interface this supplies a model of a recoverable degree-one shadow and a separate library of higher marked modes. It does not specify integral comparison coefficients, Frobenius, or a shtuka on an absolute base.

## Replay: independent face and boundary-rank scans

```js
const beat=(a,b,d)=>{for(let k=d-1;k>=0;k--){const i=Math.floor(a/3**k)%3,j=Math.floor(b/3**k)%3;if(i!==j)return (j-i+3)%3===1;}return false;};
function census(d){
 const N=3**d,F=Array.from({length:2**d+1},()=>[]),bad=Array.from({length:N},(_,k)=>{
  const p=[];
  for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){const t=+beat(i,j,d)+ +beat(j,k,d)+ +beat(k,i,d);if(t===0||t===3)p.push((1<<i)|(1<<j));}return p;
 });
 function go(mask,size,next){F[size].push(mask);for(let k=next;k<N;k++)if(!bad[k].some(p=>(p&mask)===p))go(mask|(1<<k),size+1,k+1);}
 go(0,0,0);
 function rank(k){
  if(k===0)return 0;
  const ix=new Map(F[k-1].map((x,i)=>[x,i])),B=new Map();
  for(const m of F[k]){
   let w=0n;for(let z=m;z;z&=z-1)w^=1n<<BigInt(ix.get(m^(z&-z)));
   while(w){const low=w&(-w),u=B.get(low);if(u)w^=u;else{B.set(low,w);break;}}
  }
  return B.size;
 }
 const R=F.map((_,i)=>rank(i));
 return {faces:F.reduce((s,x)=>s+x.length,0),betti:F.slice(1).map((f,i)=>f.length-R[i+1]-(R[i+2]||0))};
}
for(let d=1;d<=3;d++)console.log(census(d));
```

The face counts including the empty face are 7, 127 and 48,007. The F₂ boundary ranks recover the three Betti polynomials above independently of the recurrence.
