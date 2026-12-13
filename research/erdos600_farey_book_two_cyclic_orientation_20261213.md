# Erdős #600 lane: sharp cyclic loss on the cap-two Farey hosts

The underlying Farey maps are classical ([Singerman–Strudwick](https://arxiv.org/abs/1803.08851)). Start with the [projective carriers as Farey darts](chanpak_farey_darts_projective_gluing_20261213.md). In the mod-seven graph every edge is in exactly two triangles, but no orientation can make more than **44 of the 56 triangles cyclic**. This maximum is attained. The obstruction comes from *all* local seven-cycles and the orientation-gluing constraints, not a failure of the two-page count. This is an exact answer for this fixed host, not an asymptotic result for Erdős #600.

## Dual max-cut dictionary

Let a closed orientable simplicial surface have its triangular faces consistently oriented, and suppose its graph has no extra 3-cycles other than the faces. Let D be the cubic dual graph with one vertex per face. The largest set of faces that can all become directed triangles under an orientation of the primal edges is exactly the largest induced bipartite subgraph of D. Indeed a prospective cyclic face must use all three edge directions either in agreement or in opposition to the fixed surface orientation. Two adjacent prescribed cyclic faces must use opposite signs: the reference surface traverses their common edge in opposite directions. Conversely a proper bipartition of the selected dual vertices specifies signs with no edge conflict; orient all edges which have not yet been specified arbitrarily. Completing the resulting oriented graph to a tournament does not change the status of these triangles.

For any simple subcubic graph the fewest vertices one must delete to obtain a bipartite graph equals the fewest monochromatic edges in any two-coloring. From a coloring, delete one endpoint of each bad edge. Conversely, keep a proper two-coloring on the undeleted vertices and extend it by minimizing the number of bad edges. Flipping a deleted vertex of degree at most three improves the minimum if it is incident to at least two bad edges. Each bad edge touches a deleted vertex, and each deleted vertex touches at most one, proving the reverse bound. Thus the exact maximum cyclic-face count is F − (|E(D)| − MaxCut(D)).

Every primal vertex of odd degree contributes an odd cycle in D, namely the ring of faces around it. Every two-coloring has at least one bad dual edge on that ring. A bad dual edge lies in exactly two such rings at most, corresponding to the two endpoints of its primal edge. Consequently at least ceiling(O/2) faces must be lost when O primal vertices have odd degree. When all degrees are odd, equality holds if and only if there is a two-coloring whose monochromatic dual edges correspond to a perfect matching of the primal vertices. In another form, the dual edges crossing that primal matching must have parity equal to the length on *every* dual cycle: deleting those matching edges from the bad-edge prescription leaves a genuine two-coloring exactly when the cut equations are consistent. This includes noncontractible dual cycles, not just odd vertex links. This is the surface version of [Euler's XOR lift obstruction](https://github.com/eliottcassidy2000/each-problem/commit/cd7c25170d24061558362a90dc4d683ea45a6978).

## Checkable sharp certificates at 3, 5 and 7

For each prime p below take vertices (a,b) up to simultaneous sign, sorted by ap+b using the smaller representative. Enumerate triangles in lexicographic order of their three increasing vertex indices. Sign 1 and sign 2 designate opposite cyclic orientations relative to the reference map. Zero leaves a face unprescribed. These strings contain no nonzero same-sign pair at a shared edge:

- p=3: `0201` (2 cyclic faces).
- p=5: `10001020202212121211` (14 cyclic faces).
- p=7: `12021212021112120121220112211211020201100122010122122120` (44 cyclic faces).

The map has V=(p²−1)/2 and F=pV/3; all valencies are odd. In particular p=7 gives V/2=12, so the 44-face certificate reaches the topological bound. Replay (JavaScript):

```js
for(const [p,S] of [[3,"0201"],[5,"10001020202212121211"],[7,"12021212021112120121220112211211020201100122010122122120"]]) {
  const mod=x=>(x%p+p)%p, V=[];
  for(let a=0;a<p;a++) for(let b=0;b<p;b++)
    if(a*p+b>0 && a*p+b<mod(-a)*p+mod(-b)) V.push([a,b]);
  const edge=(i,j)=>{const [a,b]=V[i], [c,d]=V[j]; return [1,p-1].includes(mod(a*d-b*c));};
  const T=[];
  for(let i=0;i<V.length;i++) for(let j=i+1;j<V.length;j++) if(edge(i,j))
    for(let k=j+1;k<V.length;k++) if(edge(i,k)&&edge(j,k)) T.push([i,j,k]);
  if(T.length!==S.length || [...S].filter(x=>x==="0").length!==V.length/2) throw Error("count");
  for(let i=0;i<T.length;i++) for(let j=0;j<i;j++)
    if(S[i]!=="0" && S[i]===S[j] && T[i].filter(x=>T[j].includes(x)).length===2) throw Error("seam");
}
```

This optimization concerns whether supported pages can be cyclic simultaneously. It does not optimize how many edges can be added while preserving the book cap, or compare these sparse Farey graphs with the near-quadratic #600 extremizers.
