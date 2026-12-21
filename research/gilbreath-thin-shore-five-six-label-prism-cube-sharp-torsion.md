# Five- and six-label thin shores: sharp prism and cube torsion laws

Extends [Gauss's four-label tetrahedral theorem](https://github.com/eliottcassidy2000/math/blob/4ba5fa402fb3bcf220de250777591674926c05cd/research/gauss-gilbreath-four-color-shore-tetrahedral-law.md) and [Hadamard's cyclic tetrahedral refinement](https://github.com/eliottcassidy2000/math/blob/1b1d733d5883db516b3c2a330a7742b07d236afc/research/hadamard-gilbreath-tetrahedral-cyclic-torsion.md). In the same linear three-shore unread-inventory model with k thin labels and total palette m, the exact sharp leading torsion orders are
```
k=5:   3 m^4/4096 + O(m^3),   triangular prism primal / K5−edge dual.
k=6:     m^5/20736 + O(m^4),  cube primal / octahedral dual.
```
Both constants are attainable with **cyclic** torsion, not just total torsion size. The key is a dual upper bound on the graph of *label differences* that bypasses classifying all larger primal core multigraphs.

## 1. Root assignments and weighted label graphs

For k=r+1 labels normalize them to 0,e_1,...,e_r. Select r independent fundamental cycles when the circulation lattice has full rank; the union has cycle rank r. Remove bridges and compress degree-two routes as in Gauss's proof. It has at most 3r−3 compressed routes (the bound also holds for disconnected cores, r≥2). The total route half-length weight S=Σ ceil(length/2) is ≤m/2+O_k(1). Write the circulation matrix BP, with B an integral cycle basis and each row P_e in w_e times the convex hull of label roots e_i−e_j. In lower rank, a maximal minor bounds torsion by O(m^(r−1)).

For upper-bounding |det BP|, hold all but one row P_e fixed and maximize the absolute linear functional on its root polytope. Repeating on every row permits a root vector times w_e on every route. These root choices define a weighted graph H on k label vertices: each route corresponds to its chosen pair of labels, with weight w_e. Parallel edges merge by summing weights. In Cauchy–Binet, a nonzero r-row minor of P corresponds precisely to a tree in H and has magnitude the product of its weights (oriented root incidence matrices are unimodular). All B minors are 0 or ±1. Dropping the requirement that a tree of H also be a primal cotree only increases the sum:
```
|det BP| ≤ weighted spanning-tree polynomial τ(H).
```
The graph H has at most 3r−3 distinct edges, a far smaller constraint than the primal multigraph classification. This argument addresses every possible root assignment and every primal core, planar or not.

## 2. Five labels

The graph H has at most nine edges, hence embeds into K5 minus one edge with zero weights for unused edges. Average the weights over the automorphism group of K5−edge using log-determinant concavity. There are two edge orbits: six edges from the two special nonadjacent vertices to the other three (weight a), and the triangle among the other three (weight b). Its Laplacian's nonzero eigenvalues are 3a, 5a, and 2a+3b twice. Thus
```
τ=3a²(2a+3b)²=3a²(S−4a)² ≤ 3S⁴/256,
S=6a+3b.
```
Equality at a=S/8,b=S/12. The dual is the planar triangular prism, whose bounded-face cycle basis realizes precisely this reduced Laplacian by alternating face labels along its even routes. Use weights a=3h,b=2h; expanded palette is m=48h+2, and determinant 3888h⁴. This achieves 3m⁴/4096+O(m³).

## 3. Six labels: a rational certificate for the octahedron

Now H has at most twelve of the fifteen possible edges. Embed into K6 with exactly three missing edges (zero weights for extras). The missing triple has exactly five possible types: matching, path of length three, three-edge star, triangle, and a two-edge wedge plus a disjoint edge.

When the missing edges are a matching, the graph is the edge-transitive octahedron K_(2,2,2). Symmetry and log-determinant concavity give equal weights S/12. Its spanning-tree count is 384 (nonzero Laplacian eigenvalues 4,4,4,6,6 at unit weights, product divided by6). Thus τ≤384(S/12)^5=S^5/648.

For each other missing-edge pattern, here is a small exact rational certificate of strict inequality. For a listed positive integer weight vector ℓ on the remaining edges in lexicographic order, set Q=τ(ℓ), M=max_e(τ(ℓ+e_e)−τ(ℓ)). For arbitrary weights W of total S, AM–GM on the eigenvalues of L(ℓ)^(-1/2)L(W)L(ℓ)^(-1/2), using reduced Laplacians, gives
```
τ(W) ≤ Q (tr(L(ℓ)^(-1)L(W))/5)^5 ≤ S^5 M^5/(5^5 Q^4).
```
The linear derivative of τ in an individual weight is exactly the difference used in M, by the tree polynomial's multiaffinity. All four certificates satisfy the strictly integral inequality 648 M^5<5^5 Q^4.
```
path missing 01,12,23; weights 3,3,2,2,3,3,3,3,3,2,2,1; Q=34992; M=5832
star missing 01,02,03; weights 10,10,6,6,6,6,6,6,6,6,6,1; Q=3240000; M=216000
triangle missing 01,02,12; weights 3,3,3,3,3,3,3,3,3,1,1,1; Q=34992; M=5832
wedge missing 01,02,34; weights 1091,1090,910,741,888,888,741,888,888,741,567,567; Q=150718356167685255; M=75378022589490
```
For example the wedge certificate gives bound 0.00150906895... <1/648≈0.00154320988. The exact integer comparison, not a numeric optimization, proves the upper bound.

The octahedron is the dual of the planar cube. Subdivide each of its twelve primal edges into a route of length 2h, alternate face labels, and use the bounded-face cycle basis. The resulting reduced Laplacian is h times that of the octahedron; determinant 384h^5 and palette m=24h+2. This attains S^5/648 and hence the leading constant 1/20736 in m.

## 4. Preserve the sharp constants with cyclic torsion

There is a general small-perturbation device. Given a positive weight vector hL_0, add the unit-weight reduced Laplacian L_T of one chosen spanning tree of its label graph. Let f(h)=det(hL_0+L_T). If a prime p divides every codimension-one minor, then f(h)=f'(h)=0 mod p, by the cofactor derivative. Consequently p divides the integer resultant Res(f,f'). If f is squarefree over Q, this is a finite list. Checking the small exceptional residues suffices; taking h divisible by the resultant's radical is automatically safe, since L_T is unimodular.

Use these explicit trees and polynomial certificates (vertex labels start at 0):
```
Prism dual K5−01, tree 02,03,04,12:
f(h)=3888h^4+2592h^3+549h²+42h+1.
Res=2^14 3^20 11.
Only bad residue for codimension-one rank: h=1 mod2 (none at 3,11).
Palette m=48h+10.

Cube dual K6−{01,23,45}, tree 02,03,04,05,12:
f(h)=384h^5+800h^4+564h³+169h²+22h+1.
Res=2^32 3^3 127.
Bad residues: h=1 mod2, h=2 mod3 (none at127).
Palette m=24h+12.
```
This verifies cyclic torsion for every positive even h for the prism, and every positive h ≡0 or4 mod6 for the cube. The sparse unit perturbation of route weights preserves the proper planar face labels and bipartite subdivision; total palette increases by twice the number of tree edges. The bounded gaps in these progressions plus unused-color padding preserve the stated sharp leading constants for all large palette sizes.

## 5. Checkable integer certificate

The tree polynomial evaluations are ordinary reduced Laplacian determinants, so the following exact code checks the four strict inequalities. Similarly the two determinant polynomials and resultants are obtained by the displayed weighted graphs and checking codimension-one rank over the stated finite fields. No unverified numerical optimization is used.
```js
const data=[{"miss":[[0,1],[1,2],[2,3]],"W":[3,3,2,2,3,3,3,3,3,2,2,1],"Q":"34992","delta":"5832"},{"miss":[[0,1],[0,2],[0,3]],"W":[10,10,6,6,6,6,6,6,6,6,6,1],"Q":"3240000","delta":"216000"},{"miss":[[0,1],[0,2],[1,2]],"W":[3,3,3,3,3,3,3,3,3,1,1,1],"Q":"34992","delta":"5832"},{"miss":[[0,1],[0,2],[3,4]],"W":[1091,1090,910,741,888,888,741,888,888,741,567,567],"Q":"150718356167685255","delta":"75378022589490"}];
function det(A){if(!A.length)return 1n;return A[0].reduce((s,v,j)=>s+(j%2?-1n:1n)*v*det(A.slice(1).map(a=>a.filter((_,i)=>i!==j))),0n)}
for(const x of data){
 let E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(!x.miss.some(([u,v])=>u===i&&v===j))E.push([i,j]);
 function Q(W){let A=Array.from({length:5},()=>Array(5).fill(0n));E.forEach(([i,j],k)=>{let w=BigInt(W[k]);if(i<5)A[i][i]+=w;if(j<5)A[j][j]+=w;if(i<5&&j<5){A[i][j]-=w;A[j][i]-=w}});return det(A)}
 let q=Q(x.W),M=0n;
 for(let i=0;i<x.W.length;i++){let w=x.W.slice();w[i]++;let d=Q(w)-q;if(d>M)M=d}
 if(q.toString()!==x.Q||M.toString()!==x.delta||!(648n*M**5n<5n**5n*q**4n))throw Error("certificate");
}
```

The progression polygon → theta → tetrahedron → triangular prism → cube now has sharp constants on five successive label counts. In particular nonplanar primal K3,3 cannot beat the prism: the dual label graph rather than the primal root geometry supplies the sharp cap. The cube/octahedron dual explicitly connects the user's earlier triangular/hexagonal/square to Platonic-solid transition and Bott's six-/eight-phase work to a marked lattice determinant. The cyclic perturbation is an integral height repair which preserves the optimal leading volume, rather than rationalizing smaller factors away. These are finite unread-inventory results, not prime-tape realization.
