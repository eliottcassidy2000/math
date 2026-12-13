# Alexander's horned sphere and a loop blind spot on the tournament spectrum

[Alexander's 1924 sphere](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/alex11.pdf) is intrinsically a sphere, but the exterior of his embedding in the 3-sphere contains a loop that cannot contract. Successive pairs of horns hook around one another at smaller and smaller scales. By [Alexander duality](https://pi.math.cornell.edu/~hatcher/AT/ATch3.pdf#page=72), the complement has two components and zero first homology, just as for the round sphere. In particular the nontrivial exterior fundamental group is invisible even after abelianization. The lesson is to retain **which loops are filled and how that information is carried across scale**, not to identify a strongly connected tournament with a wild embedding.

## A five-vertex separation, even with full robust cut data

The [ordinary tournament topology](https://github.com/eliottcassidy2000/math/blob/b90d2b12c82379b7b612c1eabcc82c15a3d53a89/research/tournament_reachability_topology_triangle_current_20261213.md) keeps the ordered strong components (or just the component partition). The [robust spectrum](https://github.com/eliottcassidy2000/math/blob/b90d2b12c82379b7b612c1eabcc82c15a3d53a89/research/robust_tournament_topology_and_complement_line.md) keeps thresholded reachability: from x to y require that at least r arcs must be deleted to destroy reachability. Write λ(x,y) for that minimum, with zero placed on the diagonal of the matrix for display only.

Keep the named spine 0 → 1 → 2 → 3 → 4. Start from its transitive tournament and reverse the listed nonspine chords:

- A: 03, 04.
- B: 02, 04, 13.

Let A* and B* reverse every nonspine chord of A and B, respectively. These are two literal black metagraph lines: neither chord set is fixed by spine reflection. All four boards are strongly connected, have score multiset (1,2,2,2,3), and have four directed triangles. Each line therefore has zero triangle flux. Moreover the **same transposition (1 2)** identifies the entire λ matrices of A with B and of A* with B*. It is a comparison of robust data as relabelled digraphs, not a map preserving the named spine. Even the endpoint robust preorders at every threshold and the two line colors together do not recover the following loop invariant.

Let F(T) be the directed flag complex with one simplex for each transitive subtournament, viewed as an ordinary simplicial complex. Every pair is an edge; a triple is filled precisely if transitive. At the transitive end F is a full simplex. On the two strong boards above its fundamental group differs:

| Board | Filled triples | Fundamental group |
| --- | --- | --- |
| A | 012, 034, 123, 124, 134, 234 | ℤ |
| B | 013, 023, 024, 124, 134, 234 | trivial |

Proof: collapse the spanning tree of edges from vertex 0. In order 12, 13, 14, 23, 24, 34 write a,b,c,d,e,f for the six oriented edge generators, using increasing labels (not arc directions). The triples containing 0 kill the corresponding edge. The other relators are of the form g_ij g_jk = g_ik. For A, we get a=f=1 and d=b=c=e, with no remaining relation on b. For B, b=d=e=1 and a=c=f=1. Higher simplices do not change the fundamental group.

For the cut comparison, enumerate nonempty subsets S containing x but not y and minimize the number of arcs exiting S. This equals λ: deleting all exits suffices, and after any successful deletion the set reached from x has lost every one of its original exits. The following matrices for A and A* (rows in label order) become those of B and B* after simultaneously swapping rows and columns 1,2:

```
A:   01222 20223 21022 21202 11110
A*:  03222 10111 12022 12202 12220
```

## The separation persists through recursive inflation

For any tournament T with at least two vertices, replace each vertex i by a nonempty tournament U_i, and make the cross arcs uniform in the direction of the base arc. Collapsing each block to its base vertex defines a simplicial projection F(T[U_i]) → F(T). It induces **an isomorphism on fundamental groups**, regardless of the internal tournaments.

Choose one representative per block. For every vertex v use the edge from its block representative to v as a reference path, taking the constant path when v is the representative. For a cross-block edge, reference paths let its endpoints slide to their representatives across two filled triangles: any two vertices from one block and one from the other form a transitive triangle. For an internal edge, the loop obtained using its two reference paths bounds a cone on a representative from any other block, by the same transitivity property. These moves homotope every based edge loop to the representative image of its projected loop. The representative inclusion is a section, proving the isomorphism. This argument passes edge-loop fundamental groups, not arbitrary homology or full homotopy equivalences.

In particular the lexicographic powers of A and B give strong boards at every size 5^d, d≥1, with matching scores and matching cyclic-triangle counts at each level but different flag loop groups. For a uniform block of size m the outdegree at (i,v) is m times the base outdegree at i plus the inner outdegree at v. A directed triangle uses either three different blocks or one block, so its count is m³ times the base count plus the sum of internal counts. The tower maps obtained by dropping the final address coordinate induce isomorphisms on π₁. The equality of the full robust cut data was proved at the five-vertex seed, not asserted for the larger powers.

## What the analogy does and does not buy

The five-vertex example gives a second coordinate on the existing spectrum: loops modulo triangle fillings. Unlike Alexander's exterior, the two groups here are already separated by first homology. Nor does ordinary lexicographic inflation create new loop groups between scales: all its maps on π₁ are isomorphisms. An embedding-level extension would require an ambient or marked complement together with its own fillings and comparison maps, then a test whose first homology agrees while a nonabelian loop persists. For a genuine complement exhaustion the comparison maps point from smaller open sets to larger ones; that is a different object from these collapsing flag maps. No tournament is claimed to embed wildly or to realize Alexander's exterior group.

## Exact replay

```js
const assert=(p,m)=>{if(!p)throw Error(m)};
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const chords=[[0,2],[0,3],[0,4],[1,3],[1,4],[2,4]], p=[0,2,1,3,4];
function data(mask){
  let A=Array.from({length:5},()=>Array(5).fill(0)),F=[],C=[];
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
    let k=chords.findIndex(([u,v])=>u===i&&v===j);
    if(k>=0&&(mask>>k&1))A[j][i]=1;else A[i][j]=1;
  }
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++){
    const cyclic=A[i][j]===A[j][k]&&A[i][j]!==A[i][k];
    (cyclic?C:F).push(''+i+j+k);
  }
  const L=A.map((_,i)=>A.map((_,j)=>{
    if(i===j)return 0;
    let ans=Infinity;
    for(let S=1;S<31;S++)if((S>>i&1)&&!(S>>j&1)){
      let k=0;
      for(let x=0;x<5;x++)if(S>>x&1)
        for(let y=0;y<5;y++)if(!(S>>y&1))k+=A[x][y];
      ans=Math.min(ans,k);
    }
    return ans;
  }));
  const color=chords.every(([i,j],k)=>((mask>>k)&1)===(mask>>chords.findIndex(([x,y])=>x===4-j&&y===4-i)&1))?'blue':'black';
  return {F,C,L,color,degree:A.map(r=>r.reduce((s,x)=>s+x,0)).sort()};
}
const a=data(6),b=data(13),ac=data(57),bc=data(50);
const relabel=M=>p.map(i=>p.map(j=>M[i][j]));
assert(same(relabel(a.L),b.L)&&same(relabel(ac.L),bc.L),'cut matrices');
for(let x of [a,b,ac,bc]){
  assert(x.C.length===4 && x.color==='black','physical line');
  assert(same(x.degree,[1,2,2,2,3]),'score');
  assert(x.L.every((r,i)=>r.every((z,j)=>i===j||z>0)),'strong');
}
assert(same(a.F,['012','034','123','124','134','234']),'A relators');
assert(same(b.F,['013','023','024','124','134','234']),'B relators');
console.log('both end-to-end matrices, colors, scores, and relator lists verified');
```
