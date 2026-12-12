# Two tournament overlap diagonals and the geometry of matrix multiplication

## The two codecs are compatible

Use a specified Hamilton spine \(0\to1\to\cdots\to N-1\), so the free tile bits are the arcs whose endpoints are at least two apart.

* **Strict convention, \(N=n+1\):** zero-based cell \(i<j\) reads chord \((i,j+1)\); the bits \(A_{ij}\) and \(A_{ji}\) go in the two tilings. The diagonal is a separate register.
* **Overlapping convention, \(N=n+2\):** for \(i\le j\) use chord \((i,j+2)\); put \(A_{ij}\) in the first and \(A_{ji}\) in the second. At \(i=j\) both tiles read the same bit. The overlap is exactly the \(n\) shortest free chords \((i,i+2)\); an arbitrary pair of larger tilings is legal if and only if the two overlap words agree. There are \(2^{n^2}\) legal pairs, not two independent full tiling cubes. Deleting the common word and shrinking the chord coordinate recovers the strict pair; no new independent bits appear.

Both statements concern marked presentations. The n+2 convention produces **two** n+2-vertex tilings with a common word, not a single ordinary tournament recording the matrix. This connects the [older strict decomposition](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/SQUARE_AND_PRODUCT.md) and the [historical diamond codec](https://github.com/eliottcassidy2000/math/blob/main/04-computation/diamond_codec_s315.py), which used disjoint halves around an anti-diagonal.

## Seam choices are matchings; middle indices are registrations

Choose a permutation \(\sigma\), draw its seam as the perfect matching \(i\mapsto\sigma(i)\) between row and column ports, and write \(P_\sigma e_i=e_{\sigma(i)}\). Encode \(B=A P_\sigma\) by the same weak or strict codec. Then the shared word, when kept, is precisely \(A_{i,\sigma(i)}\). The perpendicular choice is the reversal \(J=P_\rho\), with \(\rho(i)=n-1-i\). The original and perpendicular shared words intersect once for odd \(n\) and are disjoint for even \(n\). More generally the relative matching \(P_\tau^{-1}P_\sigma\) controls the overlay: one alternating polygon per nontrivial cycle and one coincident edge per fixed point.

The product is exact with the inward registrations:
\[
(A_1 A_2)P_{\sigma_3}
 =B_1P_{\sigma_1}^{-1}B_2P_{\sigma_2}^{-1}P_{\sigma_3}.
\]
In one uniform flipped chart, composition is \(B_1\star B_2=B_1 J B_2\), not \(B_1B_2\); the identity is \(J\). Transpose in that same chart is \(B\mapsto J B^{\mathsf T}J\). These are coordinate identities over any semiring, including ordinary counting and Boolean reachability. The arithmetic and Boolean interpretations differ only in the sums, not in the necessary alignment. In particular putting the seam on the opposite diagonal is reversible for one complete matrix, but neglecting the connector in a product changes the action already on the identity. This is the same shared-index contraction visible in [OpenAI's matrix tensor source](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex), not a deduction of its exponent result.

## A closed diagram detects whether the new seam is real

For the dual-output trilinear tensor, consider three role banks and **erase** the chosen seam matching on each of the three factors. The support complex has the allowed role-pair coordinates as edges and one face per surviving contraction term. Rolewise reindexing makes the first two forbidden matchings identities. The third is then \(\pi\), the product of the three cyclic seam permutations, up to conjugacy; no further relabeling can change its conjugacy class. Conversely equal conjugacy classes give isomorphic role-marked supports. After normalizing, the faces are
\[
i\ne j,\qquad j\ne k,\qquad i\ne\pi(k).
\]
Thus an odd number of reversal seams leaves a reversal, while an even number cancels. This is a holonomy of the registration, not a choice of how to draw a triangular tile.

There are \(3n\) vertices, \(3n(n-1)\) edges and \(n^3-3n^2+3n-f\) faces, with \(f=|\mathrm{Fix}(\pi)|\): each single forbidden equality removes \(n^2\) triples, each pair intersects in \(n\), and all three intersect in \(f\). The flat diagonal weight gauges modulo vertex changes are the characters of integral \(H_1\), as in the [untwisted tensor torus](https://github.com/eliottcassidy2000/math/commit/4e09aaf2d24a5f62e959a7dceaf39fa1ceff8c3b).

**Four ports.** For identity, transposition, double transposition, three-cycle, four-cycle, respectively, the exact integral ranks \((b_1,b_2)\) are
\[
(2,1),\ (0,1),\ (1,4),\ (0,2),\ (0,3).
\]
There is no torsion, by the integer unit-pivot certificate below. Thus for the size-five strict tilings or the size-six overlapping ones with four ports, **erasing one perpendicular seam instead of a reflexive seam changes two winding parameters into one**. A reversal is a double transposition here. This is a different operation from restoring one diagonal cell in the original torus. At three ports, identity, transposition and three-cycle leave respectively four, two and one winding parameters (with no \(H_2\)). At two ports the flip replaces one hexagon by two filled triangles.

**Five or more ports.** Fix two first-role ports \(i,i'\). Compare weights of both triangles over the same \(j,k\), where \(j\notin\{i,i'\}\), \(k\notin\{\pi^{-1}(i),\pi^{-1}(i')\}\), and \(j\ne k\). The comparison graph is complete bipartite minus a partial matching on two sides of size \(n-2\ge3\), hence connected. The first factor's row ratio is independent of the common allowed column. A column outside any three rows gives transitivity of the ratios, so the first factor separates into vertex weights. Gauge that factor to one. For a fixed \(k\), the equation between the other two factors is again a complete bipartite graph minus a partial matching, this time on two sides of size \(n-1\); it forces one unit and its inverse, removable at the \(k\)-vertex. This works over any abelian unit group and proves \(H_1=0\) integrally. Connectedness plus the face count then gives \(b_2=n^3-6n^2+9n-f-1\). So at larger sizes the seam permutation can still change the space of two-dimensional relations even though it no longer changes the winding gauge parameters.

The dictionary distinguishes the ordered tiling codec, open seam registration, and topology of a closed contraction. None is an identification of unmarked tournament classes with matrices or an absolute shtuka construction. A next test is to see which arithmetic comparison maps preserve the complete cyclic registration, rather than just each seam separately.

## Three older observations as controls

* [Diagonal shell growth](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session222_tiling_recursions_20261107/README.md) gives isomorphic Boolean cubes by two growth methods but different Hamiltonian counts. Here too equal capacities do not make the overlaps interchangeable under a fixed observable.
* [A vertical mirror of the half tiling](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-half-tilings-extra-vertical-mirror-swaps-span-and-anti-diagonal-but-the-grid-is-coordinates-not-mirrors-opus-20260701.md) is a coordinate isometry that fails to descend to its switching-class quotient. Here column reversal is legal as a registered move, not a promise that forgetting the spine is harmless.
* The [reflected cyclic tensor](https://github.com/eliottcassidy2000/math/commit/335232a2efa6cf6e9fb5b881cfb6a4e286507af9) can retain a two-torsion winding when a parity class of turns is selected. It uses a different quotient; the present flipped-seam table has no such torsion. Retaining the actual type of registration is what distinguishes these cases.

## Exact certificate

The small-width table uses non-tree edge coordinates and integer unit elimination of face boundaries. All residual relation rows vanish, certifying that no torsion is being missed. The codec audit runs over every binary square through width four in both choices.

```javascript
function hom(P){
 const n=P.length,v=(r,i)=>r*n+i,E=[],F=[];
 const key=(u,w)=>u+","+w;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   if(i!==j){E.push([v(0,i),v(1,j)],[v(1,i),v(2,j)]);}
   if(P[i]!==j)E.push([v(2,i),v(0,j)]);
 }
 const D=Array.from({length:3*n},(_,i)=>i),find=i=>D[i]===i?i:D[i]=find(D[i]);
 const L=[];
 for(const [u,w] of E){const a=find(u),b=find(w);if(a===b)L.push(key(u,w));else D[a]=b;}
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)
   if(i!==j&&j!==k&&i!==P[k])F.push([key(v(0,i),v(1,j)),key(v(1,j),v(2,k)),key(v(2,k),v(0,i))]);
 let A=F.map(f=>L.map(k=>+f.includes(k))), dim=L.length;
 for(let k=0;k<dim;k++){
  const i=A.findIndex(r=>Math.abs(r[k])===1);
  if(i<0)continue;
  const [u]=A.splice(i,1);
  for(const r of A){const s=r[k]*u[k];for(let j=0;j<dim;j++)r[j]-=s*u[j];}
  A=A.map(r=>r.filter((_,j)=>j!==k));k--;dim--;
 }
 const rest=A.filter(r=>r.some(Boolean));
 return {v:3*n,e:E.length,f:F.length,dim,rest,components:new Set(D.map((_,i)=>find(i))).size,h2:A.length-rest.length};
}
const P={2:["01","10"],3:["012","102","120"],4:["0123","1023","1032","1203","1230"],5:["01234","10234","10324","12034","12304","12340","12043"],6:["012345","543210","123450"]};
const expect={2:[[1,0,1],[0,0,2]],3:[[4,0,1],[2,0,1],[1,0,1]],4:[[2,1,1],[0,1,1],[1,4,1],[0,2,1],[0,3,1]],5:[[0,14,1],[0,16,1],[0,18,1],[0,17,1],[0,18,1],[0,19,1],[0,19,1]],6:[[0,47,1],[0,53,1],[0,53,1]]};
for(const [n,ps] of Object.entries(P))ps.forEach((s,i)=>{
 const z=hom([...s].map(Number)), key=[z.dim,z.h2,z.components];
 if(z.rest.length||JSON.stringify(key)!==JSON.stringify(expect[n][i]))throw Error(s);
 console.log({n,s,...z});
});
for(let n=1;n<=4;n++){
 let a=0;
 for(let x=0;x<2**(n*n);x++){
  const M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(x>>(n*i+j))&1));
  for(const Q of [M,M.map(r=>r.slice().reverse())]){
   const U=new Map(),L=new Map();
   for(let i=0;i<n;i++)for(let j=i;j<n;j++){U.set(i+","+(j+2),Q[i][j]);L.set(i+","+(j+2),Q[j][i]);}
   for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    const y=i<=j?U.get(i+","+(j+2)):L.get(j+","+(i+2));
    if(y!==Q[i][j]||(i===j&&y!==L.get(i+","+(i+2))))throw Error("codec");
   }
   a++;
  }
 }
 console.log({n,codecRoundTrips:a});
}
```
