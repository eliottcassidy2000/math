# Hall leakage factors over one-parent separators

For finite two-parent Hall leakage with positive rational row coefficients, the cost of the marked decoder can be charged to the **worst single block of the shared-exit multigraph**, not to the sum of defects across all blocks. A child block (with all its descendants) sends one of two messages at its parent articulation: **a negative witness with the articulation zero**, or one exact rational coefficient **γ multiplying the absolute articulation value**. This solves the finite compact model, not the realization problem or [Erdős #600](https://conjectures.io/problems/erdos600-erdos-600-parts-i).

For each block B let k_B be the size of a row set whose deletion admits a consistent magnitude gauge and t_B the size of a parent set whose deletion makes that block bipartite. Given these sets per block, the multiplicative parameter in the running time is at most
```
max_B (1+2·3^(k_B))^(t_B) · poly(3^(max_B k_B)),
```
times a polynomial in the full input size. Local marks can also be found by the [unmarked gain/parity algorithms](https://github.com/eliottcassidy2000/math/blob/774a4aa89dfe74cfb953857f053e85f94d00dc48/research/erdos600_hall_find_unmarked_gain_and_parity_defects_fpt_20261214.md). For example, a chain of triangles with independently unequal edge ratios has O(1) local marks even though both global minimum defect counts can grow with the length of the chain.

## 1. A real-valued boundary with a two-part exact message

The decision trial is
```
F_λ(x) = Σ_e |a_e x_u + b_e x_v| + Σ_v (s_v−λ m_v)|x_v|,
```
where s_v is the sum due to one-parent exits and m_v>0 is the source mass (one in the original coordinates). Decide whether some vector has F_λ<0. Assign each multigraph edge to its block; assign each vertex unary to the highest block containing it in a rooted block–cut tree, once only. Handle disconnected components separately. A reduced leaf block B has arbitrary rational unary coefficients from lower messages. If its articulation is r, call the block objective J.

First test J on x_r=0. If it can be negative there, extending the reconstructed branch assignment by zeros gives a negative witness for the whole trial. Otherwise J≥0 on x_r=0. On the affine slice x_r=1, subdivide by all input and exit signs. On each nonempty polyhedral cell J is linear. Every recession direction has x_r=0 and has derivative equal to J evaluated on that direction, because the cell signs agree with the nonzero directions. Thus the linear function is bounded below in each cell and attains a minimum. There are finitely many cells, and their orthant restrictions make them pointed, so some slice minimizer is a vertex of a cell. Write its minimum as γ. Global sign reversal and scaling give
```
min_(x: x_r=z) J(x) = γ |z|   for every real z.
```
At z=0 the minimum is zero. This proves exact elimination: add γ to the parent's unary at r and store the unit-root minimizing assignment for reconstruction. A zero-boundary check is necessary: disconnected negative charge can otherwise be hidden by an apparently harmless pinned mode. At the root block, ask the unpinned negative decision, after all messages are added.

## 2. The existing alphabet survives the pin and the new unaries

For the zero-boundary negative test, normalize the source on the unpinned vertices to weighted ℓ¹ mass one; choose a vertex of a sign cell. The active-zero two-parent exits on its nonzero support have exactly one connected component, or one could perturb independently on two components while preserving the linear normalization. Rows meeting the pinned zero vertex are simply additional unary terms. For the slice x_r=1 use its cell vertex above: any nonzero active component avoiding r can be rescaled slightly in both directions without changing any tight row or the pin, which contradicts extremality. The sole surviving component therefore has a spanning tree rooted at r. This is the [active-tree certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) with a boundary value instead of a global normalization. The objective's unary signs play no part in the vertex argument.

In the [marked magnitude gauge](https://github.com/eliottcassidy2000/math/blob/21f5b70e621932791d1865e0ca63e926af92b396/research/erdos600_hall_unequal_exit_fpt_marked_gain_defects_20261214.md), normalize the good component containing r so that its gauge value at r is 1. Then the pinned value is still 1 in gauged coordinates, and each tree path uses each marked row at most once. The same symmetric alphabet of size ≤1+2·3^(k_B) suffices; the unpinned test can rescale the chosen tree root to absolute value one. Enumerate only the block's marked parents, switch its bipartite remainder, pin the boundary if present, and minimize by the same ordered-label Monge cut. A fixed mark contributes only unary or constant terms to the remaining problem. Child coefficients γ likewise stay unary. Blocks are processed in sequence, so the exponential factors do not multiply.

The rational bit lengths remain polynomial even when the block tree has long paths. A stored unit-root minimizer is reconstructed by multiplying original edge ratios along active-tree paths, one path within each traversed block. Concatenation has length at most the original graph order; zero messages use the zero assignment. Each γ is the sum of original exit and unary values at this reconstructed assignment and not a recursively repeated power of a rational expression. Use the original active-tree rational separation bound to bisect the global h, and compute the exact ratio of the negative witness at the upper endpoint once the bracket is narrower than that bound.

## 3. One row can pay for both kinds of mark and remain in the cost

In response to the [joint-mark question](https://app.slack.com/archives/C0CR5PHT4LR/p1797248915905879), label edge u→v by the **signed** gain −a_e/b_e in the multiplicative group of nonzero rationals. If deleting r_B rows of a block balances all signed cycles, take a signed gauge g_v on the remaining rows. Under x_v=g_v y_v all good rows are positive coefficients times |y_u−y_v|. A marked row has either this Monge sign already, or the |a y_u+b y_v| sign. Pin one endpoint of each marked row of the latter kind, at most r_B parents. Every marked row stays in the original objective. If it is also a magnitude defect, its absolute ratio is just one of the same r_B marked ratios used to build the alphabet. Thus a joint mark pays for both operations without dropping leakage. The joint-edits parameter is an alternative, not uniformly smaller than the separate parameters (many odd cycles can share one deletable parent).

One can find those joint marks by [Cygan–Pilipczuk–Pilipczuk, Group Feedback Vertex Set](https://arxiv.org/abs/1112.6255), including its explicitly stated infinite-group word-oracle extension. For a budget r, subdivide each row by a unique row vertex, placing its gain on the first half and identity on the second. Replace every parent by r+1 twins, attaching every former half-edge to each twin with unchanged label. Any deletion of at most r vertices leaves a representative of each parent. A balanced residual lifted graph restricts to balanced gains on one such representative per parent and all surviving rows. Conversely any balanced original row deletion lifts potentials identically to all twins. Thus the minimum budget test gives actual row marks, not a cheaper parent deletion. The rational word test just multiplies and compares exact signed fractions; it does not factor them. Searching the budgets until success can be done separately in each block.

## Archive links that changed the move

- [June owner-cut recursion](https://github.com/eliottcassidy2000/math/blob/bc149587c984f2bd1d514835a07fe62aa6989801/04-computation/lrc14_charal_owner_cut_recursion_prototype_codex_20260628.py) keeps a terminal exit or named debt. Here the corresponding debt is a negative zero-boundary witness, which cannot be recorded only as a regular boundary coefficient.
- [November pentagon-port winding](https://github.com/eliottcassidy2000/math/blob/bc149587c984f2bd1d514835a07fe62aa6989801/05-knowledge/results/moore_fixed_order_spectra_20261124/PENTAGON-PORT-ATLAS.md) normalizes individual seams along a path but preserves winding at a cycle closure. Here the gain-cycle defects stay inside their biconnected blocks; a shared articulation cannot itself support a new simple cycle.
- [December rooted theta block gluing](https://github.com/eliottcassidy2000/math/blob/bc149587c984f2bd1d514835a07fe62aa6989801/05-knowledge/results/weil_erdos23_rooted_theta_odd_girth_block_gluing_20261211.md) retains the value at the shared root before compressing. Here continuous signed homogeneity reduces all nonzero root values to a unit-root problem rather than a finite root-sign choice.

## Exact replay

The replay exhausts active-tree candidates for 128 weighted two-triangle graphs joined at one articulation, across 36 trial values each. It compares the direct global decision with the two-part leaf message using integer arithmetic: 4,608 comparisons, 1,683 negative zero-boundary witnesses and 2,925 scalar reductions. This checks the gluing identity; it is not a benchmark for the min-cut or GFVS subroutines.

```js
const abs=x=>x<0n?-x:x;
function candidates(edges,rootRange,Q){
 const ans=[];
 for(let mask=0;mask<1<<edges.length;mask++){
  const es=edges.filter((_,i)=>mask>>i&1), support=new Set(es.flatMap(e=>e.slice(0,2)));
  if(es.length && support.size!==es.length+1)continue;
  for(const root of rootRange){
   if(es.length&&!support.has(root))continue;
   const x=Array(5).fill(0n);x[root]=Q;
   let bad=false;
   for(let repeat=0;repeat<=es.length;repeat++)for(const [u,v,a,b] of es){
    if(x[u]&&!x[v]){if(a*x[u]%b)throw Error('nonintegral');x[v]=-a*x[u]/b;}
    if(x[v]&&!x[u]){if(b*x[v]%a)throw Error('nonintegral');x[u]=-b*x[v]/a;}
    if(x[u]&&x[v]&&a*x[u]+b*x[v]!==0n)bad=true;
   }
   if(!bad&&es.every(([u,v])=>x[u]&&x[v]))ans.push({root,x});
  }
 }
 return ans;
}
const top=[[0,1],[1,2],[2,0],[2,3],[3,4],[4,2]];
let tested=0, unbounded=0,reduced=0;
for(let seed=0;seed<128;seed++){
 const E=top.map(([u,v],i)=>[u,v,BigInt(1+((seed*(2*i+3)+i)%5)),BigInt(1+((seed*(3*i+5)+2*i+1)%7))]);
 const Q=E.reduce((p,[u,v,a,b])=>p*a*b,1n), U=E.slice(0,3), V=E.slice(3);
 const all=candidates(E,[0,1,2,3,4],Q), left=candidates(U,[0,1,2],Q), right=candidates(V,[2,3,4],Q);
 const lp=left.filter(z=>z.root===2), lz=left.filter(z=>z.x[2]===0n);
 for(let n=0n;n<=35n;n++){
  const cost=(ed,sites,x)=>7n*ed.reduce((s,[u,v,a,b])=>s+abs(a*x[u]+b*x[v]),0n)-n*sites.reduce((s,v)=>s+abs(x[v]),0n);
  const global=all.some(({x})=>cost(E,[0,1,2,3,4],x)<0n);
  let local=lz.some(({x})=>cost(U,[0,1],x)<0n);
  if(local)unbounded++;
  else{
   const gamma=lp.map(({x})=>cost(U,[0,1],x)).reduce((a,b)=>a<b?a:b);
   local=right.some(({x})=>Q*cost(V,[2,3,4],x)+gamma*abs(x[2])<0n);
   reduced++;
  }
  if(global!==local)throw Error([seed,n,global,local]);
  tested++;
 }
}
console.log({tested,unbounded,reduced});
```

## Parallel improvement: quotient-tree alphabets also stay block-local

[Weil's joint menu enumeration](https://github.com/eliottcassidy2000/math/blob/c155dd7c543871c7538e5de5132666cd17d3c206/research/erdos600_hall_joint_gain_tree_menus_20261214.md) and [Fermat's independent quotient-tree and joint-mark proof](https://github.com/eliottcassidy2000/math/blob/aedc33eddf80307ba580798373ce41879d467d18/research/erdos600_hall_quotient_tree_small_alphabets_and_joint_faults_20261214.md) appeared in parallel. The pinned active tree above is still a tree, so contract its good edges before menu enumeration, rooting the contracted tree at the pinned component. In the zero-boundary trial root in any live component as before. Replacing the large universal alphabet by these local menus gives the improved parameter factor max_B 2^O(k_B log(k_B+2)+t_B log(k_B+2)) times polynomial input overhead. In particular the joint row variant uses 2^O(r_B log(r_B+2)) in each block, both for locating marks by the cited GFVS algorithm and for decoding; the worst block controls the exponent. The zero-boundary test and scalar transfer are unchanged.
