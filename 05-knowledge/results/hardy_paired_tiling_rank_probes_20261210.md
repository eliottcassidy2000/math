# A second marked tournament reads the inverse of the first

**Status: PROVED.** Applies to the independent two-sided board over F₂, not the shifted adjacency whose lower entries are constrained; see [spine diagonal versus shifted minor](hamiltonian_spine_matrix_diagonal_20261202/README.md). Continuation of the [paired-tiling rank obstruction](hardy_tiling_rank_and_deep_wedge_period_20261210/README.md).

## Fixed-seam rank probes

Let U be the strict upper result of a marked Hamilton-spine tiling, so its bits are the arbitrary off-spine chords. Keep the seam all ones. On the second marked tiling set all lower bits to zero except the bit at (j,i), for i<j. For this one-chord probe the combined board is A+e_j e_i^T, where A=I+U. Its rank is n−1 precisely when (A^−1)_(i,j)=1, and n otherwise.

Indeed, multiply on the left by A^−1. For I+u v^T with u=A^−1 e_j and v=e_i, the kernel can only lie in span(u). On u the map acts by 1+v^T u, so the kernel is exactly one-dimensional when that scalar is zero. In characteristic two that means v^T u=1. Thus the rank responses read every free entry of the unit upper triangular inverse. Inverting it recovers the original tile. Equivalently, the bit read on (j,i) is the parity of all strictly increasing chord paths from i to j, since (I+U)^−1=I+U+…+U^(n−1). It need not equal the direct chord. For example at n=3, if only u₀₁=u₁₂=1, the probe at (2,0) loses a rank even though u₀₂=0.

These n(n−1)/2 probes are an optimal number of binary answers, even allowing adaptive tests that each return a single bit, when all marked upper tilings are allowed. There are 2^[n(n−1)/2] possible inputs, and the test outputs are binary. The probes use one fixed seam and valid independent lower tiles: each is a marked spine with only one free chord set. The result does not give the same budget when a probe must be specified as an unmarked metagraph node.

## Rank changes under simultaneous spine rolling

Suppose both marked spines close to directed Hamilton cycles. Roll both spines one position in the same direction and carry the seam by the same index shift on the overlap. The old and new n-square boards have a common principal (n−1)-square core after reindexing: delete the first position of the old board and last position of the new board. A chord (i,j+1) on the new core is the chord (i+1,j+2) on the old one. Adjoining one row and column raises rank by between zero and two, hence the old and new ranks differ by at most two. Over a lag h, the matched core has size n−h, and the bound is 2h over every field. This is a local bound on changing marked charts, not a rank on unmarked nodes.

The one-step binary bound is sharp even with the same tournament in both tiles and a constant seam. Use the four-vertex tournament with arrows 0→3, 1→0, 2→0, 2→1, 3→1, 3→2. The cycle (1,0,3,2) has zero upper chords in this chart, so with zero seam and the same lower tile its board is zero. Roll to (0,3,2,1): the only upper chord bit equal to 1 is (1,2) in zero-based board indices, and its transpose is the only lower bit. The board now has rank two.

[The seminar's Farey refinement](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941195544229) suggested measuring a chart transition against the unchanged core rather than comparing global summaries. The conserved core here comes from relabeling a spine, not from a Farey cone.

## Replay

Node.js. Expected `{ boards: 33867, probes: 502170 }`. Covers all upper tilings through board order six. The replay computes each rank bit, then verifies the reconstructed inverse by multiplication.

```js
function rank(rows,n){
 const piv=Array(n).fill(0);let r=0;
 for(let x of rows)for(let i=n-1;i>=0;i--)if(x&(1<<i)){
  if(piv[i])x^=piv[i];else{piv[i]=x;r++;break;}
 }
 return r;
}
let boards=0,probes=0;
for(let n=1;n<=6;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let z=0;z<2**pairs.length;z++){
  const A=Array.from({length:n},(_,i)=>1<<i);
  pairs.forEach(([i,j],k)=>{if(z&(1<<k))A[i]|=1<<j;});
  const B=Array.from({length:n},(_,i)=>1<<i);
  for(const [i,j] of pairs){
   const trial=A.slice();trial[j]^=1<<i;
   const r=rank(trial,n);if(r<n-1)throw Error('probe changed rank by more than one');
   if(r<n)B[i]|=1<<j;
   probes++;
  }
  for(let i=0;i<n;i++){let x=0;for(let j=0;j<n;j++)if(A[i]&(1<<j))x^=B[j];
   if(x!==(1<<i))throw Error([n,z,i]);}
  boards++;
 }
}
console.log({boards,probes});
```
