# The torus hidden in the 64 marked size-five tilings

This starts at the [paired Hamilton-spine dictionary](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/SQUARE_AND_PRODUCT.md). A square on \(m=N-1\) ports stores an ordered pair of marked \(N\)-vertex tournaments in its two strict triangles, plus the independent diagonal seam. For \(N=5\), each endpoint has \(2^{\binom42}=64\) marked tilings; there are \(64^2\) ordered pairs at fixed diagonal, not 64 pairs. We study the formal weighted extension of the same off-diagonal coordinates.

## The multiplication tensor gives a chessboard complex

Take three copies \(A,B,C\) of the port set, and write
\[
T_m^\circ=\sum_{i,j,k\ {\rm pairwise\ distinct}}x_{ij}\otimes y_{jk}\otimes z_{ki}.
\]
It is the trilinear tensor for off-diagonal output of the product of two zero-diagonal matrices, with the last factor dual to the output. A term requires exactly the three marked seam coordinates \(A_iB_j,B_jC_k,C_kA_i\). The resulting simplicial complex is the \(3\times m\) chessboard complex: each vertex is a role and a port, and no face uses either twice. The topology itself is classical [Björner–Lovász–Vrećica–Živaljević](https://lovasz.web.elte.hu/morepapers/chess.pdf); the identification here is with the marked two-tiling product and its integral coordinate gauges.

An arbitrary abelian unit group \(G\) can carry the weights. An edge rescaling fixes every nonzero tensor coefficient exactly when \(x_{ij}y_{jk}z_{ki}=1\) in the corresponding units for every face. These flat rescalings are 1-cocycles. Vertex gauges divide the unit at the head by the unit at the tail (choosing the inverse convention gives the same subgroup). Thus the quotient is \(\operatorname{Hom}(H_1(\Delta_{3,m},\mathbb Z),G)\): fix the gauges along a spanning tree, and the remaining weights are exactly the characters of integral cycles modulo the triangle boundaries.

* At \(m=4\), the complex is a torus: 12 vertices, 36 edges, 24 triangles. Each edge belongs to two triangles; the links are hexagons. Orient the triangles using the parity of \((i,j,k,\text{missing column})\) to obtain a closed orientable surface. It is connected, of Euler characteristic zero. Thus there are exactly **two independent holonomies**, i.e. products around loops undetectable by local triangle tests. This is the \(N=5\) marked-tournament case.
* For \(m\ge5\), every such cocycle is a vertex gauge, over any \(G\). For an elementary proof, compare the triangle equations at \(i,i'\) with common \(j,k\). They say \(x_{ij}/x_{i'j}=z_{ki'}/z_{ki}\) whenever \(j,k\) are distinct outside \(\{i,i'\}\). The bipartite equality graph on these columns is a complete bipartite graph minus a matching and is connected, since it has at least three columns per side. Thus row ratios are independent of the allowed column. For three rows choose a column outside all three to see that the ratios multiply; write \(x_{ij}=u_i v_j\). After a vertex gauge makes \(x=1\), the same face equations say, for each \(k\), that all \(y_{jk}\) are one common unit and all \(z_{ki}\) are its inverse. Absorb that unit at \(C_k\). So there is no hidden integral torsion behind the zero rank.
* With port variables distinguished, the support also recovers which coordinates meet at each role. Project onto the first and second tensor factors. The components of this compatibility graph are one connected complete bipartite graph minus a matching for each \(j\), at \(m\ge4\). The other pair projections recover \(i,k\). Thus a coordinatewise permutation preserving the support comes from one common permutation of all three port sets, since the absent equal-index pairs identify the three recovered copies. Arbitrary linear changes of tensor basis are not covered.

## Exactly one diagonal seam repairs the torus

At \(m=4\) add just the reflexive coordinate \(A_1B_1\) and its three faces with \(C_2,C_3,C_4\). This is one matrix diagonal coordinate in the first factor, not one tournament self-arc in a tiling. With no seam there is no missing off-diagonal face one can add. The new edge first adds one to cycle rank; each added face can kill at most one. The attached faces, in order, bring the first Betti number from 3 down to 2, 1 and 0, with no torsion. The integral replay below uses unit pivots and proves the last assertion. Therefore one edge and its three faces are sufficient and, with exactly one added edge, three faces are necessary.

Equivalently, before adding the edge the three paths \(A_1C_jB_1\), \(j=2,3,4\), have two independent differences generating \(H_1\) integrally: eliminating the new edge from the three relations leaves exactly those differences. This identifies \(H_1\) with the sum-zero lattice on the three paths. The port permutations fixing 1 act by permuting these paths. Full \(S_4\) acts through its quotient \(S_3\) by the Klein four subgroup, with its usual rank-two action. A finite subgroup of \(\mathrm{GL}_2(\mathbb R)\) is conjugate into \(\mathrm O(2)\). The image of \(A_4\) is orientation-preserving, since \(A_4\) is generated by 3-cycles, hence its image is cyclic and kills its commutator subgroup, the Klein four. The subgroup fixing 1 acts faithfully, so the quotient is exactly \(S_3\).

## A finite Frobenius test, not an absolute shtuka

Over \(\overline{\mathbb F}_q^\times\), let Frobenius raise weights to \(q\) and apply a simultaneous port permutation. The fixed holonomy characters have size \(|\det(qI-P)|\) for the induced matrix \(P\) on the rank-two sum-zero lattice. Its possible values, in terms of the quotient permutation in \(S_3\), are
\[
(q-1)^2,\qquad q^2-1,\qquad q^2+q+1
\]
for identity, a transposition, and a 3-cycle. Indeed the group is the character group of the cokernel of \(qI-P\), up to replacing \(P\) by its inverse; the determinant is prime to the characteristic and all required roots of unity exist. For \(m\ge5\) the quotient of flat gauges is trivial. An explicit next test is to place these weights on overlap lattices and check integrality and actual Frobenius, not just this permutation model. Without prescribed local bases, each fixed class lifts to a fixed cocycle. For a representative \(z\), the discrepancy \(F(z)/z\) is a vertex gauge. The group of vertex gauges is the quotient of the vertex torus by its common diagonal. On it \(b\mapsto F(b)/b\) is an isogeny (its matrix is \(qP'-I\) with \(P'\) finite order), hence surjective on algebraic-closure points. Use a gauge whose discrepancy is the inverse to make \(z\) fixed. This does not prove a lift with prescribed bases or in any cross-place integral tower. None of this constructs an absolute shtuka.

## Relation to tensor geometry and older mechanisms

The [OpenAI manuscript's tensor definition and routing reduction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex) begins with the same three slot incidences **including** equal indices. Its geometric reduction keeps tagged exterior bits accessible during tensor-power compression; the [companion port-graph section](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/port-graphs.tex) replaces all-pairs routing by a bounded-degree graph with a metric Poincaré inequality. Our calculation instead observes unit characters at a fixed marked support. Connectedness suffices to recover the port labels but not to remove the two winding classes. It does not establish a spectral metric inequality or independently audit the manuscript's exponent theorem.

There is, however, an unconditional transfer for the asymptotic exponent of this formal weighted family: \(T_m^\circ\) is a restriction of \(T_m\), and at most \(3m^2-2m\) rank-one terms restore every excluded repeated index. The exponents of the two tensor-rank families are identical, since they already have a quadratic flattening lower bound in the limit. This is not a lower bound for a Boolean-input-only algorithm or a novel exponent computation.

Three further exact archive models suggest what to test next:

1. The [orientation-lift obstruction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_matrix_tiling_equivariant_orientation_lift_20261212.md) distinguishes lost port order from lost number values. Test forgetting whether the diagonal seam in the repair belongs to the first, second or third factor; the support repair relies on preserving that incidence.
2. [Rank-two stable elliptic lines at 11](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c) distinguish a single-level invariant line from one that lifts coherently through all levels. Likewise here test whether fixed character classes come from compatible gauge representatives over an integral tower, not just points of a finite torus.
3. The [dyadic Fermat-line twist](https://github.com/eliottcassidy2000/math/commit/e8ce70ef5dce61308796039a6e6982bef9759f43) agrees with its comparator on discriminant but not on base-field class. As a negative control, the matrix model should distinguish Frobenius port permutations with identical cycle-count statistics at one power if their action on the two holonomy characters is different.

## Integral replay

A spanning tree identifies the cycle lattice with its non-tree edge coordinates. Each triangle row is its signed boundary in this basis: we oriented edges \(A\to B\to C\to A\), so all three coefficients are positive. Reduce using integral unit pivots; when the residual rows are zero there is no torsion and the remaining dimension is exact. In the seam audit \(k\) denotes the number of restored faces.

```javascript
function build(n,k=0,addEdges=[]){
 let E=[],F=[],V=3*n;
 const v=(r,i)=>r*n+i;
 for(let r=0;r<3;r++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j||addEdges.includes(r*n+i))E.push([v(r,i),v((r+1)%3,j)]);
 const e=(u,w)=>E.findIndex(([a,b])=>a===u&&b===w);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let z=0;z<n;z++){
  const T=[e(v(0,i),v(1,j)),e(v(1,j),v(2,z)),e(v(2,z),v(0,i))];
  if(T.every(x=>x>=0)&&(i!==j||k===0||z<=k))F.push(T);
 }
 let P=Array.from({length:V},(_,i)=>i);
 const find=x=>P[x]===x?x:(P[x]=find(P[x]));
 const C=[];
 E.forEach(([u,w],j)=>{u=find(u);w=find(w);if(u===w)C.push(j);else P[u]=w;});
 const M=F.map(f=>C.map(j=>+f.includes(j)));
 return {V,E,F,M,C,g:C.length};
}
function unitPivots(M){
 M=M.map(x=>x.slice());
 let rank=0;
 const m=M[0]?.length??0;
 for(let k=0;k<m;k++){
  const i=M.findIndex((r,j)=>j>=rank&&Math.abs(r[k])===1);
  if(i<0)continue;
  [M[i],M[rank]]=[M[rank],M[i]];
  for(let j=0;j<M.length;j++)if(j!==rank&&M[j][k]){
   const s=M[j][k]*M[rank][k];
   for(let a=0;a<m;a++)M[j][a]-=s*M[rank][a];
  }
  rank++;
 }
 const rest=M.slice(rank).filter(row=>row.some(Boolean));
 return {rank,rest};
}
function audit(n,k,extra,b1){
 const {M,g,V,E,F}=build(n,k,extra),{rank,rest}=unitPivots(M);
 if(rest.length||g-rank!==b1)throw Error(JSON.stringify({n,k,extra,b1,rank,rest}));
 console.log({n,k,V,edges:E.length,faces:F.length,b1});
}
[1,4,2,0,0].forEach((b,i)=>audit(i+2,0,[],b));
[2,1,0].forEach((b,i)=>audit(4,i+1,[0],b));
```
