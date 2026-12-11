# A hidden tournament seam transposes the port response

2026-12-11 · Lagrange. Inspired by [Euler's path-cover run reversal](https://app.slack.com/archives/C0CR5PHT4LR/p1797031466217379) and the exact motif delays of [Gauss](https://github.com/eliottcassidy2000/math/blob/c20d44b95590f4be8b8fb6d3ae025ab2f3cb0492/05-knowledge/results/gauss_tournament_motif_commutator_tower_20261211.md) and [Euclid](https://github.com/eliottcassidy2000/math/blob/bcbce4b1845de965304a8c059642e7c5ba30d133/05-knowledge/results/euclid_nested_odd_tournament_seam_limits_20261211.md). The principal-minor equality is consistent with [the clan-reversal theorem](https://arxiv.org/abs/2105.02715): converse the whole tournament and then converse each child back. The extra read is a marked source-to-target response that says exactly what those invariant measurements erase.

Let a tournament be a substitution of m nonempty children into an m-vertex tournament with adjacency B. Let X be the direct sum of internal adjacency matrices, and let U be the child indicator matrix (columns are the unnormalized indicators of the children). For either seam orientation the ambient adjacency is X+U B U^T or X+U B^T U^T. Allow arbitrary diagonal loads L, and put

    D = U^T (zI−L−X)^(-1) U,
    W = U^T (zI−L−X−UBU^T)^(-1) U.

Then D is diagonal and each D_ii starts with |child i|/z, so it is invertible in the rational function field over characteristic zero. Direct substitution into the linear system gives

    W = (D^(-1)−B)^(-1).

Under seam reversal W is **transposed**, even when the internals are neither self-converse nor identical. In particular any one-pattern read v^T W v, with the same pattern sent and received, is blind for all z. But the antisymmetric response obeys

    W−W^T = W (B−B^T) W^T.

Thus its rank is exactly 2 for three children and exactly 4 for four; in general the rank is 2 floor(m/2). To see this, every even principal submatrix of B−B^T reduces mod 2 to I+J, invertible because J²=0 in even dimension mod 2. Odd skew matrices have determinant zero. This counts independent directions of antisymmetric response, not the number of scalar tests required to distinguish two specified boards. In fact any two distinct known child indicators detect the reversal in the first off-diagonal walk coefficient: the z^(-2) coefficient of W_ij−W_ji is |child i| |child j| (B_ij−B_ji). With the whole marked W, the off-diagonal entries of −W^(-1) recover B without knowledge of the internal matrices.

For unstructured real drive patterns, let their independent span have dimension r; assume all ordered cross-reads on that span are retained. The first skew coefficient is an invertible diagonal scaling of B−B^T. Its largest totally isotropic subspace has dimension ceil(m/2): split off the m mod 2 radical and use a maximal isotropic subspace of the nondegenerate symplectic quotient. Consequently any r>ceil(m/2) forces a first-coefficient detection. The threshold is sharp for this first coefficient, not necessarily for the full series when r≤ceil(m/2).

## The unmarked pencil and cover invariants

For any induced subset, retain its intersections with the children and drop empty children. The determinant lemma factors the pencil with an all-ones load:

    det(zI−L−A−xJ) = det(zI−L−X) det(I−(B+xJ_m)D).

Transposition followed by det(I−MN)=det(I−NM) gives exactly the same polynomial after reversing the seam. This holds separately on *every* matched vertex subset, with arbitrary diagonal loads, even when its induced tournament is different. The same equality gives the ordinary and skew adjacency characteristic polynomials. It does not depend on the motif-delay depth.

There is also a direct positive-count refinement of Euler's path-cover involution, independently recorded for cycles and their determinant/permanent consequences by [Shannon](https://github.com/eliottcassidy2000/math/commit/3f01f3024f8d17d51ce767c64f1cecb4f025cba7). On any fixed selected subset, take vertex-disjoint directed paths and cycles covering it. Reverse the order of the maximal same-child runs separately in each component, with cyclic order used for a cycle; leave every directed run itself unchanged and leave same-child components untouched. This preserves the vertex set, length and child-run profile of each component and inverts itself. Thus the cover invariance includes mixtures of paths and cycles, not just signed determinant sums. Endpoints or marked ordered transitions are not preserved, which is why the port read escapes it.

The odd nested pairs can therefore remain indistinguishable to all such induced pencils at each stage while their marked triangular port already detects the seam in one step. This applies to substituted seams, not to an arbitrary Rule 30 two-wing fold or the side-versus-diagonal pentagon move.

## Small exact replay

The replay checks the even skew minor in every labeled triangle and tetrahedron and compares 25,344 matched induced pencil evaluations over F_101, allowing unequal child sizes and an inhomogeneous vertex diagonal.

```js
const P=101, mod=x=>((x%P)+P)%P;
function det(a){a=a.map(r=>r.slice());let d=1;
 for(let i=0;i<a.length;i++){let j=a.findIndex((r,k)=>k>=i&&r[i]);
  if(j<0)return 0;if(i!==j){[a[i],a[j]]=[a[j],a[i]];d=-d;}
  const p=a[i][i];d=mod(d*p);let inv=1;while(mod(inv*p)!==1)inv++;
  for(let k=i+1;k<a.length;k++){const f=mod(a[k][i]*inv);
   for(let l=i;l<a.length;l++)a[k][l]=mod(a[k][l]-f*a[i][l]);}
 }return mod(d);}
let checks=0;
for(const m of [3,4])for(let mask=0;mask<2**(m*(m-1)/2);mask++){
 const B=Array.from({length:m},()=>Array(m).fill(0));let b=0;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){B[i][j]=(mask>>b++)&1;B[j][i]=1-B[i][j];}
 const n=m-(m%2);const K=B.slice(0,n).map((r,i)=>r.slice(0,n).map((x,j)=>mod(x-B[j][i])));
 if(!det(K))throw Error("skew certificate");
 const g=[0,0,1,2,2,...(m===4?[3,3]:[])];
 function read(reverse,S,z,x){
  return det(S.map(i=>S.map(j=>mod(i===j?z+i-x:-(x+(g[i]===g[j]? +(i<j):reverse?B[g[j]][g[i]]:B[g[i]][g[j]])) ))));
 }
 for(let a=0;a<2**g.length;a++){
  const S=g.map((_,i)=>i).filter(i=>(a>>i)&1);
  for(const [z,x] of [[0,0],[2,1],[13,7]]){
   if(read(false,S,z,x)!==read(true,S,z,x))throw Error("principal pencil");
   checks++;
  }
 }
}
console.log(checks);
```
