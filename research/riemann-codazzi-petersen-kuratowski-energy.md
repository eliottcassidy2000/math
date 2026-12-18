# A Codazzi defect that reads the two Kuratowski exits from Petersen

[Bourzik, Dani and Nabil, arXiv:2612.03660](https://arxiv.org/html/2612.03660v1) prove that invariant Codazzi tensors on connected solvable Riemannian Lie groups are parallel. The paper is not a planarity theorem. Here is a literal bridge through a graph-defined metric Lie algebra, retaining the physical branch lengths in the [archived Petersen flow calculation](https://github.com/eliottcassidy2000/math/blob/e2d995a66342d88d6bd15a1e2916586cd614891a/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md). The earlier [Kneser dictionary](https://github.com/eliottcassidy2000/math/blob/4bab7df3da066821e4316342310ffcbcb7551a9f/04-computation/experiments/trees5_petersen_kneser_20261005.py) instead treats the edges of K5 as Petersen vertices; it is not the same map as contraction.

## 1. Encode the graph as a two-step nilpotent metric Lie algebra

Give each vertex a unit basis vector x_i and each oriented edge a unit central vector z_ij. The only nonzero brackets on basis elements are [x_i,x_j]=sqrt(w_ij) z_ij on edges of positive weight w. Jacobi is automatic since the bracket lands in the center. Reversing the chosen orientation changes a central sign, not the geometry. Use the Koszul product L from the paper. A symmetric tensor A gives a defect
`D_A(x,y)=[L_x,A]y−[L_y,A]x`.
Use the norm squared summed over unordered pairs from this orthonormal basis (ordered pairs would double all reported energies).

Fix diagonal vertex values lambda_i, but allow arbitrary symmetric A with those fixed vertex diagonal entries. Then the exact minimum is
```
min ||D_A||² = (1/8) sum_(ij) w_ij (lambda_i−lambda_j)².
```
It is attained by the diagonal completion with edge eigenvalue mu_ij=(lambda_i+lambda_j)/2.

Indeed, for a diagonal A, put a=lambda_i−mu and b=lambda_j−mu on each edge. The only nonzero residual components are the three slots from the pairings of x_i,x_j,z_ij. Their squared contribution is
```
w_ij/4 * ((a+b)²+a²+b²)
= (w_ij/8)(lambda_i−lambda_j)²
  + (3w_ij/2)(mu−(lambda_i+lambda_j)/2)².
```
Allowing off-diagonal tensor entries cannot lower the value: independently flipping each vertex sign and flipping the edge sign by the product of its endpoints gives orthogonal Lie automorphisms. The characters on distinct basis axes are distinct. Averaging A over these flips kills all off-diagonal entries, retains its prescribed entries and cannot increase squared defect by convexity and equivariance. This is an exact minimization, not an analogy between norms.

For a connected graph, the only symmetric invariant Codazzi tensors are scalars. The source theorem makes them parallel. Commutation with L_zij forces a symmetric parallel A to act as a scalar on each edge's two-dimensional vertex plane, since L_zij is a nonzero rotation there and zero off it. Connectivity propagates that scalar to all vertices, and commutation with L_xi forces the same scalar on each z_ij. The proof uses graph connectivity, not planarity.

## 2. The Petersen exits retain different energies

Normalize the sum of squared vertex labels to one and require zero mean. With the edge labels optimized, the minimum defect is algebraic connectivity divided by eight:

| Graph | Graph Laplacian gap | Minimum optimized defect |
|---|---:|---:|
| K5 | 5 | 5/8 |
| K3,3 | 3 | 3/8 |
| Petersen | 2 | 1/4 |

For Petersen, the diameter-two identity A_P²+A_P=2I+J gives adjacency eigenvalues 1 and −2 off constants, hence gap 2.

* **Contract the five spokes.** Impose equality of scalar labels at each spoke's ends. Spoke energies vanish and each remaining edge becomes one edge of K5. The exact quadratic form is the unweighted K5 form in the five quotient labels. If retaining the ten-vertex norm of the old graph, each quotient label is counted twice, and the normalized gap in defect units is 5/16, not 5/8.
* **Delete an outer vertex, then suppress its three degree-two neighbors.** The archive identifies the result as K3,3 with a matched triple of branch paths of length two. Minimizing over the labels at the degree-two sites halves the weight on those three matching edges; the other six retain weight one. More generally a path of length ell gives effective conductance 1/ell under harmonic averaging. This is dual to the old **current** ledger, where one fixed flow through a length-ell path costs ell times its squared current. The biadjacency of the reduced graph is J_3−I_3/2, with weighted degrees 5/2. Its Laplacian spectrum is 0, 2, 2, 3, 3, 5, giving optimized gap 1/4 in the norm on the six surviving labels. Treating the suppression as unweighted K3,3 incorrectly predicts 3/8.

The weighted reduction concerns optimized potential labels, and does not claim equality of the spectrum on all nine original vertices. The graph flow lattice, the tensor calculation, and the minor relation are three named objects. In particular none implies a fixed-term Pollock representation.

## Exact arithmetic check of the local energy

Double the Koszul coefficients, use integer vertex and edge labels, and compare the cleared squared norm. The following verifies 240 cases on the three actual graphs.

```js
const edges=(n,test)=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat().filter(([i,j])=>test(i,j));
const complete=edges(5,()=>true), bip=edges(6,(i,j)=>i<3&&j>=3);
const P=[...Array.from({length:5},(_,i)=>[i,(i+1)%5]),...Array.from({length:5},(_,i)=>[5+i,5+(i+2)%5]),...Array.from({length:5},(_,i)=>[i,5+i])];
function calc(n,E,lambda,mu){
 const N=n+E.length, L=Array.from({length:N},()=>Array.from({length:N},()=>new Int8Array(N)));
 for(let r=0;r<E.length;r++){
  const [i,j]=E[r],z=n+r;
  L[i][j][z]=1; L[j][i][z]=-1;
  L[i][z][j]=L[z][i][j]=-1;
  L[j][z][i]=L[z][j][i]=1;
 }
 const w=lambda.concat(mu);let norm4=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=0;k<N;k++){
  const t=(w[j]-w[k])*L[i][j][k]-(w[i]-w[k])*L[j][i][k];norm4+=t*t;
 }
 return norm4;
}
let checks=0;
for(const [n,E] of [[5,complete],[6,bip],[10,P]])for(let k=0;k<80;k++){
 const l=Array.from({length:n},(_,j)=>2*((k*(j+1)+j*j)%11-5));
 const m=E.map(([i,j])=>(l[i]+l[j])/2),b=m.map((x,j)=>x+(k+j*j)%9-4);
 const q=E.reduce((t,[i,j])=>t+(l[i]-l[j])**2,0);
 if(2*calc(n,E,l,m)!==q||2*calc(n,E,l,b)!==q+12*b.reduce((t,v,j)=>t+(v-m[j])**2,0))throw Error("energy");
 checks++;
}
if(checks!==240)throw Error("coverage");
```
