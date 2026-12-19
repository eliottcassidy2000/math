# The ternary directed residue law counts components and one cyclic quotient

[Hardy's orientation-blind graphic law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d3f446658f5a0864ac7a39eddd90d476ab4de34a/research/hardy-shared-residue-tests-graphic-cycle-law.md) has a [shifted characteristic-three version](https://github.com/eliottcassidy2000/math/blob/7d68470879e4b55c32157af0ac46eed2ef3d0325/research/shifted-residue-forest-law-directed-triangle.md). Use independent vertex labels x_i in F3 and call an arc i→j a failure if x_j−x_i=1. The construction is an instance of [additive gain-graph coloring](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v16i1r121); the following tournament-specific closed form calculates the entire all-pass count at the smallest ternary scale.

**Theorem.** For a nonempty tournament T with k strong components, the number of labels passing on every arc is
```
3k + 3  if T is a blow-up of a directed triangle into three nonempty tournaments;
3k      otherwise.
```
The exceptional case has k=1. Its three blocks are uniquely determined up to rotating their cyclic order. Thus the entire joint-success probability at q=3 is found by a directed connectivity calculation and one cyclic modular-decomposition test, rather than summing over edge subsets.

### Proof
Constant labels always contribute 3. If precisely two labels occur, they are an unordered pair of residues. Between them one direction is forbidden and the other allowed. The color classes therefore form a nontrivial directed cut. A tournament's strong components are in a linear/transitive order and each such cut is an initial segment of that order. Conversely every nontrivial initial segment gives exactly one valid labeling for each unordered pair. The two-color count is 3(k−1).

If all three labels occur, their classes must interact by the reverse directed color cycle. Conversely a directed-triangle blow-up permits exactly three rotations of its color labels. To see uniqueness, any proper module lies inside one block: if it contains vertices in two blocks, every vertex of the third distinguishes those two and must belong to the module. A vertex of that third block together with vertices of the first two then forces all the remaining vertices into the module. So the three blocks are precisely the maximal proper modules. There can only be one such partition. A directed-triangle blow-up is strong, proving the claimed separation of terms.

### Meaning of the marked forest and its blind spot
A forest never changes its law under the shift: choose a root label in each component, then propagate along the forest, so every set S of forced failures on a forest has probability 3^(−|S|) and all edge reports are independent. A named triangle has all-pass probability 2/9 when directed and 1/3 when transitive. Global converse remains invisible, under negating all labels. Even the all-arc count is coarser than the named triangle laws: a four-vertex tournament with source or sink adjoining a cyclic triple, and the strong four-vertex tournament, all have total count 6, but the strong one has two directed triples instead of one.

For labels in any characteristic-three vector space and a single fixed nonzero shift α, first partition vertices by their assigned cosets of the line F3α. Between cosets failures are impossible. Conditional on that coset partition, the induced tournament on each part has exactly the ternary count above after translating labels to its coset. This gives a vertex-partition formula for the all-pass count at every extension-field size, though the compact SCC expression is specific to one coset.

### Replay
```js

let checks=0,counts={};
for(let n=1;n<=5;n++){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 counts[n]={};
 for(let t=0;t<2**E.length;t++){
  let A=Array.from({length:n},()=>Array(n).fill(0));E.forEach(([i,j],k)=>{if(t&(1<<k))A[i][j]=1;else A[j][i]=1});
  let R=A.map((r,i)=>r.map((x,j)=>x||+(i===j)));
  for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)R[i][j]||=R[i][k]&&R[k][j];
  const k=R.filter((r,i)=>r.every((x,j)=>j>=i||!x||!R[j][i])).length;
  let total=0,three=0;
  for(let c=0;c<3**n;c++){
   let y=c,x=Array.from({length:n},()=>{let z=y%3;y=Math.floor(y/3);return z;});
   if(E.some(([i,j])=>A[i][j]?(x[j]-x[i]+3)%3===1:(x[i]-x[j]+3)%3===1))continue;
   total++;three+=+(new Set(x).size===3)
  }
  if((three!==0&&three!==3)||total!==3*k+three||(k>1&&three))throw Error([n,t,k,three,total]);
  counts[n][total]=(counts[n][total]??0)+1;checks++;
 }
}
console.log({checks,counts});
```
This is a finite-field graph model, not a construction of an absolute shtuka.
