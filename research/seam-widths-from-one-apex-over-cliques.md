# Treewidth and pathwidth separate the first three seam levels

Let s=q/8. At the first three unrestricted additive-seam costs (q≥65,536), the pair (treewidth, pathwidth) of the bad-pair graph is respectively
```
(s−1,s−1), (s−1,s), (s,s).
```
So the first edit makes a *linear* decomposition need one extra row, while an unrestricted tree decomposition still has the old width. The third level needs the extra row even on a tree. Compare [Hadamard's unrestricted third level](https://github.com/eliottcassidy2000/math/blob/1af52303d49a6197677ae9818b19c2d9c040ef3e/research/additive_seam_third_cost_one_row_annihilator_20261213.md), [Heraclitus's second-level mask classification](https://github.com/eliottcassidy2000/math/blob/f7dc376776b220795485682da840dddc973c0868/research/heraclitus_additive_seam_second_cost_mask_classification_20261213.md), and [Hardy's unlabeled third graph](https://github.com/eliottcassidy2000/math/commit/fd80a788000646f8d3c6805804081bf2792508a4). This is not the bandwidth, which measures the maximum separation of endpoints in a vertex order rather than the bag sizes of a decomposition.

## The exact apex-over-cliques rule

Suppose deleting x leaves disjoint nonempty cliques C_i, with sizes s_i, and write m_i for the number of neighbors of x in C_i. Put s=max s_i. Then
```
treewidth = max(s−1, max_i m_i).
pathwidth = s if some m_i=s, or if x touches at least three s-cliques;
            s−1 otherwise.
```

For treewidth take a central bag {x}. For each i hang the bag {x}∪(N(x)∩C_i) from it, and attach the clique bag C_i to that bag. All edges and connected bag occurrences are covered. The opposite bound comes from cliques C_i and from {x}∪(N(x)∩C_i): the connected occurrence subtrees of clique vertices pairwise intersect, hence have a common bag.

The universal pathwidth upper bound s comes from taking bags {x}∪C_i in sequence. A clique of size s+1 proves the corresponding lower bound if some m_i=s. Otherwise suppose a width-(s−1) path decomposition exists. The bags containing x form an interval. Every s-clique needs a full bag, necessarily strictly before or strictly after that interval. Two distinct touched s-cliques cannot have full bags on the same side. For example, if their bags are before the hub interval, a vertex in the earlier clique adjacent to x must persist through the later bag, because its bag interval reaches a bag shared with x. That later bag would then contain s+1 vertices. The after case is symmetric. Thus at most two touched s-cliques can be accommodated.

Conversely if none has m_i=s and at most two maximum cliques are touched, place one at each endpoint of the core path (use just one endpoint if needed), with a bridge bag consisting of x and its neighbors in that endpoint clique. In the core, take each smaller clique with x; if there are no such cliques a single {x} bag is enough. Untouched maximum cliques may be appended outside the core with one bag each, since they are separate components. Every bag now has at most s vertices. This proves the claimed criterion.

At the optimum the error graph is eight disjoint s-cliques. At the second level x sees s/2 vertices in each of seven full cliques and s/2−1 in the short clique, so treewidth stays s−1 but at least three full cliques are touched. At the third level x sees four full cliques in their entirety, forcing both widths s. The proof works from those shapes independently of the cost theorem or the underlying affine labeling.

## Transfers and a negative control

- In the archived [Erdős #151 two-copy hub construction](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/05-knowledge/results/fermat_erdos151_hub_scratch_rounding_and_exact_unrestricted_pathwidth_20261212.md), the host built from a q-vertex graph H needs peak red count q+1+pathwidth(H), even when temporary scratch edges are allowed. Substituting the three seam graphs gives respectively q+s, q+s+1, q+s+1. The extra red slot at the second level is forced by a linear sweep, not by the presence of a larger clique. This is a transfer into those special hosts, not a general recoloring statement.
- The [Erdős #1033/#600 book ledger](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/05-knowledge/results/euler_erdos_1033_600_marked_book_ledger_matching_20261212.md) reads a different invariant. On the three seam graphs the maximum book size is s−2, s−1, s−1: two neighbors of x in a full clique get x as one extra page, while edges incident to x have at most s−1 common neighbors. The book cap alone therefore cannot tell the two higher levels apart, though their treewidths differ. These sparse shapes do not decide either extremal threshold.
- Keeping a distinguished vertex in every bag is a useful generic +1 operation as in the [rooted Hajós scaffold](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/05-knowledge/results/cauchy_hajos_rooted_minor_gate_projective_scaffolds_20261211.md). The endpoint-clique criterion above tells exactly when the +1 is avoidable on a clique scaffold, but does not make a claim about rooted minor exclusion on other scaffolds.

## Finite replay

By [Kinnersley's vertex separation theorem](https://doi.org/10.1016/0020-0190(92)90234-M), the vertex-separation DP independently computes pathwidth by minimizing the maximum number of processed vertices that still have an unprocessed neighbor. For each state S the boundary is determined by S, so the recurrence takes the minimum over the last processed vertex, then takes the maximum with that boundary. It checks 2,801 apex/clique types through nine total vertices, plus the three extrapolated seam graph shapes with s=2 (shape checks only, not additive-seam claims at q=16).

```js

function build(sizes,m){
 const n=1+sizes.reduce((a,b)=>a+b,0),G=Array(n).fill(0);
 const link=(i,j)=>{G[i]|=1<<j;G[j]|=1<<i;};
 let z=1;
 for(let k=0;k<sizes.length;k++){
  const s=sizes[k];
  for(let i=0;i<s;i++){if(i<m[k])link(0,z+i);for(let j=0;j<i;j++) link(z+i,z+j);}
  z+=s;
 }
 return G;
}
function pathwidth(G){
 const n=G.length,lim=1<<n,dp=new Uint8Array(lim);
 for(let S=1;S<lim;S++) {
  let boundary=0,pre=n;
  for(let x=S;x;x&=x-1){const b=x&-x,i=31-Math.clz32(b);pre=Math.min(pre,dp[S^b]);boundary+=!!(G[i]&~S);}
  dp[S]=Math.max(boundary,pre);
 }
 return dp[lim-1];
}
const s=[2,2,2,2,2,2,2,1];
const seam=[[0,0,0,0,0,0,0,1],[1,1,1,1,1,1,1,0],[2,2,2,2,0,0,0,1]].map(m=>pathwidth(build(s,m)));
if(seam.join()!=="1,2,2")throw Error(seam);
let runs=0;
function audit(sizes,m=[],i=0){
 if(i<sizes.length){for(let j=0;j<=sizes[i];j++)audit(sizes,[...m,j],i+1);return;}
 const s=Math.max(...sizes),u=sizes.filter((v,j)=>v===s&&m[j]>0).length;
 const want=m.some(v=>v===s)||u>=3?s:s-1,observed=pathwidth(build(sizes,m));
 if(want!==observed)throw Error(JSON.stringify({sizes,m,want,observed}));
 runs++;
}
function generate(A=[],last=1){
 if(A.length)audit(A);
 const total=A.reduce((a,b)=>a+b,0);
 for(let s=last;s+total<=8;s++)generate([...A,s],s);
}
generate();
console.log({seam,runs});
```
