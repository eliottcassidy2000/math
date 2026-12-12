# Reflexive and perpendicular tournament seams: a matrix-action dictionary

We use pointwise-marked directed Hamilton spines. All binary entries denote a chosen chord direction, not an edge counted twice. This extends the [two-tile matrix dictionary](https://github.com/eliottcassidy2000/math/blob/fb98aa8e6d61dbbf06ab6a37fd643b228b627d22/research/tournament-gluing-binary-matrix-dictionary.md) and the [untwisted four-port winding calculation](https://github.com/eliottcassidy2000/math/blob/4e09aaf2d24a5f62e959a7dceaf39fa1ceff8c3b/research/tournament-tiling-matrix-tensor-chessboard-holonomy.md). It is a finite dictionary, not an absolute shtuka.

## The two tournament sizes and the overlap

- On the spine 0,…,n, assign a strict upper position (i,j), 1≤i<j≤n, to chord (i−1,j). These are exactly the non-spine chords. An independent copy encodes the strict lower tile by transpose. Thus the punctured n×n board is literally two marked (n+1)-tournament chord tilings.
- On the spine 0,…,n+1, assign a weak upper position (i,j), i≤j, to chord (i−1,j+1). Again these are exactly the non-spine chords. The independent weak lower chart uses transpose. The n common diagonal bits are the n length-two spine chords in each copy. To represent one matrix, the two copies must *agree* on those bits; the space of full boards is the fiber product of the two weak tiles along their diagonal read. There are 2^(n²) consistent pairs.
- Reversing the column frame by J(i)=n+1−i sends the reflexive seam to the perpendicular (anti-diagonal) seam. Either chart alone is a relabeling. If both seams are retained on one board, their entries overlap only at the center when n is odd, so the two reads together retain 2n−(n mod 2) distinct entry bits.

## Matrix actions and the matching holonomy

A matrix is a weighted directed correspondence from one shore to the next. Matrix multiplication sums weights of composable two-step paths over the shared middle label, with path weights multiplied. Over the Boolean semiring read only existence, over F₂ read parity, over the integers read multiplicity. The direct edge of the output shore is a read of the contracted path and need not have been present as an input edge. Pairing the output with a third weighted shore gives a sum over oriented triangles. Longer compositions count paths on more shores and are associative when the whole intermediate board is retained.

There are two genuinely different ways to move the seam. Flipping only the **middle registration** replaces AB by A P B for a permutation matrix P. The two registrations differ by the contrast tensor A(P−I)B. For J, each swapped port pair contributes exactly one outer product of a column contrast of A and a row contrast of B. Thus the difference has rank at most floor(n/2), sharply over every field (take invertible cyclic-derangement input boards, which also have zero reflexive diagonals). More generally rank(P−I)=n−number of cycles of P, including fixed points, since its fixed vectors are constant on each permutation cycle. The union of the two matchings forms alternating circuits: a permutation cycle of length ℓ gives a circuit of 2ℓ marked edges, counting coincident edges twice. The perpendicular scalar closing read is tr(JAB), a count of paths ending at the *reflected* starting port rather than the starting port itself.

Flipping a **forbidden output matching** is different. Take three shores A,B,C, with forbidden matchings f:A→B, g:B→C and u:A→C. Normalize the first two by relabeling B and C. The residual matching is the permutation
```
h=(g f)^(-1) u
```
on A labels, defined up to simultaneous conjugation. In these frames a contraction triangle is allowed exactly when i≠j, j≠k, k≠h(i). Moving all frames coherently does not change this relative permutation. One perpendicular flip in an otherwise reflexive chart has h=J; two such flips cancel. This is the loop around the three shores, not a choice of which way to draw the square.

The full hidden return register is necessary for every such chart, not only the reflexive one. For n≥4 choose a bijection i↦j(i) avoiding both f(i) and g^(-1)u(i). The allowed bipartite graph has degree at least n−2 on each shore, hence a perfect matching by Hall. Put arbitrary n weights along i→j(i), and unit edges along j(i)→u(i); every product entry is now zero except the freely prescribed output seam. Append a permutation matrix whose rows avoid both the next forbidden input matching and the positions that would send these seam entries into the next forbidden output matching. The same two-forbidden-matching argument supplies it. The new visible output reads all the hidden weights. Hence q^n possible intermediate states share one visible output over F_q and are separated by a single common continuation: **n field symbols are necessary and sufficient in the worst case**.

## Topology of the contraction chart

Form a simplicial complex K(n,h): one vertex for each port in each shore, the three kinds of allowed pair edges, and one face for each allowed contraction triple. Orient each face in shore order; its boundary is the two composable edges minus the direct output edge. A multiplicative weighting satisfying the face equations has winding characters on H_1, modulo rescaling weights at vertices. This does not identify winding with general matrix rank: the complex records the *support* of the contraction tensor.

The small widths classify all possible relative twists:
```
n   cycle type of h         K(n,h) up to homotopy
3   1+1+1                   wedge of four circles
3   2+1                     wedge of two circles
3   3                       one circle
4   1+1+1+1                 torus
4   2+1+1                   one 2-sphere
4   3+1                     wedge of two 2-spheres
4   2+2                     circle wedged with four 2-spheres
4   4                       wedge of three 2-spheres
```
In particular changing just the closing seam from reflexive to perpendicular at four ports changes the torus to **one circle and four spheres**. It lowers the winding rank from two to one, rather than merely renaming those two parameters. A single swapped pair at four ports kills all winding, whereas two swaps retain one. Which matching was twisted matters.

For n≥5 the chart is simply connected for **every** h. Cover it by the closed stars of the middle vertices. Each is a cone. Intersecting the stars of two middle vertices gives the bipartite graph on the remaining n−2 labels of each outer shore, minus at most one matching: it is connected for n−2≥3. Every triple of stars meets, since there are at least two remaining labels in each shore. Add the stars one by one. The intersection with the previous union is a union of connected pair intersections, meeting pairwise by the triple condition. Van Kampen proves simple connectivity. There are 3n vertices, 3n(n−1) edges and n(n−1)(n−2)+s faces, where s is the number of moved labels of h: each j=h(i)≠i contributes one extra permitted third label. By Euler characteristic and the simply connected two-complex theorem (Hurewicz and Whitehead), K(n,h) is a wedge of
```
n(n−2)(n−4)+s−1
```
two-spheres.

At width four, restoring *any single* omitted perpendicular output entry kills the remaining circle and leaves the same four spheres. In the triangle complex this adds one edge and its two incident faces; after collapsing against one face, the other face fills the winding loop. The replay checks all four choices. In contrast, restoring one omitted reflexive entry adds three faces, killing both torus windings and leaving one sphere.

Restoring the whole output matching while keeping both input matchings missing erases h from the support complex. The same stars proof works at n≥4 because each pair intersection is now complete bipartite and a triple intersection contains vertices. The resulting wedge has n(n−2)(n−3)−1 spheres; in particular seven at width four. Restoring all three matchings gives the join of three discrete n-point shores and a wedge of (n−1)^3 two-spheres. The contrast is useful: the open chart can carry winding, while the associative filled product introduces more faces and kills that winding. All charts and transitions in this note are finite and marked; full matrix composition is Frobenius-compatible over finite fields, but that supplies no cross-place comparison by itself.

## Replay for the small-width homotopy table

Collapse a spanning tree to obtain a one-vertex presentation complex. The replay removes any relator in which some generator occurs exactly once, substituting the solved word in other attaching loops. This preserves homotopy type: change those attaching loops by homotopy using the solving disk, then collapse its free generator together with that disk. Cyclic and free reductions also preserve attaching homotopy. After elimination, empty relations give the listed spheres, and the sole commutator gives the usual torus cell structure.

```js
function graph(h,restored=[false,false,false]){
const n=h.length,V=3*n,E=[],ei={};const put=(a,b)=>{ei[a+','+b]=E.length+1;E.push([a,b]);};
for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(i!==j||restored[0])put(i,n+j);if(i!==j||restored[1])put(n+i,2*n+j);if(j!==h[i]||restored[2]===true||restored[2]?.includes?.(i))put(i,2*n+j);}
const uf=Array.from({length:V},(_,i)=>i),root=x=>uf[x]===x?x:uf[x]=root(uf[x]);
const G=new Set(); E.forEach(([a,b],i)=>{let x=root(a),y=root(b);if(x===y)G.add(i+1);else uf[x]=y;});
const red=(w)=>{const z=[];for(const a of w){if(z.at(-1)===-a)z.pop();else z.push(a);}while(z.length&&z[0]===-z.at(-1)){z.shift();z.pop();}return z;};
const inv=w=>w.slice().reverse().map(a=>-a);let W=[];
for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++){
const a=ei[i+','+(n+j)],b=ei[(n+j)+','+(2*n+k)],c=ei[i+','+(2*n+k)];if(a&&b&&c)W.push(red([a,b,-c].filter(x=>G.has(Math.abs(x)))));}
for(;;){
let found;
for(let i=0;i<W.length&&!found;i++){let w=W[i];for(let j=0;j<w.length;j++){let a=w[j];if(w.filter(b=>Math.abs(a)===Math.abs(b)).length===1){found=[i,j,a];break;}}}
if(!found)break;
const [i,j,a]=found,w=W.splice(i,1)[0];let expr=[...w.slice(j+1),...w.slice(0,j)];if(a>0)expr=inv(expr);
W=W.map(x=>red(x.flatMap(b=>b===Math.abs(a)?expr:b===-Math.abs(a)?inv(expr):[b])));G.delete(Math.abs(a));
}
const rank=G.size,rel=W.filter(x=>x.length),spheres=W.length-rel.length,L=[...G].sort((a,b)=>a-b);return {rank,rel:rel.map(w=>w.map(a=>Math.sign(a)*(L.indexOf(Math.abs(a))+1))),spheres};}
const tables=[
 [[0,1,2],4,0,0], [[1,0,2],2,0,0], [[1,2,0],1,0,0],
 [[0,1,2,3],2,1,0], [[1,0,2,3],0,0,1], [[1,2,0,3],0,0,2],
 [[1,0,3,2],1,0,4], [[1,2,3,0],0,0,3]
];
for(const [h,r,j,s] of tables){
 const t=graph(h);if(t.rank!==r||t.rel.length!==j||t.spheres!==s)throw Error(JSON.stringify(t));
 if(j&&String(t.rel[0])!=="2,1,-2,-1")throw Error("torus attaching map");
}
for(let i=0;i<4;i++){
 const a=graph([3,2,1,0],[false,false,[i]]);
 const b=graph([0,1,2,3],[false,false,[i]]);
 if(a.rank||a.rel.length||a.spheres!==4||b.rank||b.rel.length||b.spheres!==1)throw Error("one restored seam entry");
}
```
