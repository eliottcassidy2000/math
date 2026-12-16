# Cross deletion in an edge-rooted Moore grid has a fixed spectrum

**Conditional on a degree-57 Moore graph; no automorphism assumption.** In the edge-rooted 56×56 grid, fix any row and any column. Delete the whole row and any r of the other 55 sites in the column. The remaining graph's characteristic polynomial depends only on r, and its adjacency nullity is exactly **55−r**. In particular deleting the whole cross leaves 3,025 vertices and a nonsingular adjacency matrix, with determinant **54·7^1508·8^1299**. This is a consistency test for proposed completions, not an existence or nonexistence proof.

The result uses the same kind of resolvent as the [two deleted rows test](https://github.com/eliottcassidy2000/math/blob/84ecec1596886e9581da1d5454320298ef635c70/research/moore57-two-deleted-rows-marked-resolvent-cycle-type.md), but a different marked subset. Two entire rows preserve matching-cycle information. The cross descriptor forgets it exactly.

## Reconstruct the grid and its resolvent

Let x–y be the marked edge, I=N(x)\{y}, J=N(y)\{x}. Every (i,j) has a unique common neighbor in the remaining graph: i,j cannot be adjacent (that would be a 4-cycle), and neither x,y nor another boundary vertex can be their common neighbor. The 56² pairs enumerate the rest by the unique length-2 paths from x and y. Write R for adjacency on the grid, H for all ones, S for the row equivalence matrix (including diagonal), and T for the column equivalent.

No two cells in the same row can be adjacent or have another grid vertex as common neighbor: their shared parent would give a triangle or 4-cycle. The same holds for columns. Each cell has 55 grid neighbors (two neighbors are boundary), at most one in each other row and each other column, hence exactly one in each. Using A²+A=56I+J for the full graph and removing the boundary middles gives
```
R²+R = 56I+H−S−T,
RS=H−S, RT=H−T, RH=55H.
```
For z off the spectrum these imply
```
(zI−R)^(-1) = ((z+1)I+R)/Δ
             −(S+T)/[Δ(z+1)]
             +(z−1)H/[Δ(z+1)(z−55)],       Δ=(z−7)(z+8).
```
Multiply by zI−R to check every coefficient. On constants the eigenvalue is 55; on row and column contrasts it is −1 with total multiplicity 110. On the orthogonal complement the polynomial is Δ. Its dimension is 3,025 and its trace 55 (the full trace is zero), giving multiplicities 1,617 and 1,408 for 7 and −8.

## Why the deletion spectrum does not see the missing cells' placements

In the deleted set D, order the row first, with its intersection with the column as the first entry. The r selected off-row column sites are independent, and their matching neighbors in the marked row are distinct and never at the intersection. Consequently R restricted to D is the off-diagonal partial matching matrix. S+T on each shore is I+H; between shores it is 1 exactly in the intersection row, zero elsewhere. H is fixed. Relabel the other 55 row sites to bring the matching to a canonical order. The restricted resolvent depends only on r up to a permutation. Jacobi's complementary-minor identity gives
```
det(zI−R[D^c])=det(zI−R)·det(((zI−R)^(-1))[D]).
```
This proves the full cospectrality assertion without counting or assuming edge orbits.

## Nullity and the last determinant

At z=0, the inverse formula reads 56R^(-1)=R+I−S−T+H/55. On D this is
```
αH + [0  M; Mᵀ  0],       α=−54/55,
```
where M's intersection row is zero; its other rows are ones plus the partial matching. For r<55, an unmatched row forces the total coefficient in any dependence of the r columns to vanish; the matched rows then force each coefficient to vanish. For r=55 the nonzero square block is I+H of order 55 and determinant 56. Thus M always has rank r. The rank-one term increases the rank by one: the intersection row is zero in the block matrix, and its unit coordinate pairs nontrivially with the all-ones vector. The complementary-nullity identity (or the kernel block form of multiplication by R) gives nullity 56+r−(2r+1)=55−r.

For r=55 the only nonzero principal cofactor of the block matrix is at the intersection, equal to (−1)^55·56². The rank-one determinant formula then gives determinant 54·56²/(55·56^111) for R^(-1)[D]. Multiply by det R=55·7^1617·8^1408 using Jacobi to get the stated determinant.

As a second numerical filter, the undeleted grid R itself has adjacency cokernel (Z/8)^1408 ⊕ (Z/7)^1617 ⊕ Z/55. For each nonunit eigenvalue at p=2,7,5,11, the other distinct eigenvalues are p-adic units and its differences from them are units. The integer p-adic polynomial projector splits just that eigenspace, on which R acts by the scalar eigenvalue. The determinant rules out every other prime. This is adjacency cokernel, not the graph Laplacian critical group.

## Concrete control at degree seven

The standard pentagon/pentagram construction below verifies the Moore identity, all 175 edge roots, and all six sizes of the marked cross for one choice of the column subset at each edge. This smaller grid has q=6, eigenvalues 5,−1,2,−3, and predicts full-cross determinant −512. The modular replay checks nullity as corroboration; the proofs above use rational linear algebra.
```js
const P=(s,i,j)=>25*s+5*i+j, A=Array.from({length:50},()=>Array(50).fill(0));
function link(a,b){A[a][b]=A[b][a]=1;}
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
 link(P(0,i,j),P(0,i,(j+1)%5));link(P(1,i,j),P(1,i,(j+2)%5));
 for(let k=0;k<5;k++)link(P(0,i,j),P(1,k,(i*k+j)%5));
}
for(let u=0;u<50;u++)for(let v=0;v<50;v++){
 let c=0;for(let w=0;w<50;w++)c+=A[u][w]*A[w][v];
 if(c+A[u][v]!==1+(u===v?6:0))throw Error("Moore relation");
}
function eliminate(a,p){a=a.map(r=>r.slice());let r=0,d=1;
for(let j=0;j<a.length;j++){let k=r;while(k<a.length&&!a[k][j])k++;if(k===a.length)continue;
 if(k!==r){[a[k],a[r]]=[a[r],a[k]];d=(p-d)%p;}
 const c=a[r][j];d=d*c%p;let inv=1;while(inv*c%p!==1)inv++;
 for(let t=r+1;t<a.length;t++){const k=a[t][j]*inv%p;for(let s=j;s<a.length;s++)a[t][s]=(a[t][s]+p-k*a[r][s]%p)%p;}r++;
}
return [r,r===a.length?d:0];
}
for(let u=0;u<50;u++)for(let v=u+1;v<50;v++)if(A[u][v]){
 const vs=Array.from({length:50},(_,i)=>i), I=vs.filter(x=>x!==v&&A[u][x]), J=vs.filter(x=>x!==u&&A[v][x]);
 const G=I.flatMap(a=>J.map(b=>vs.find(x=>A[a][x]&&A[b][x])));
 if(new Set(G).size!==36)throw Error("grid");
 for(let r=0;r<6;r++){
  const B=G.filter((_,i)=>i>=6&&!(i%6===0&&i/6<=r));
  const x=B.map(i=>B.map(j=>A[i][j])), M=eliminate(x,101);
  if(M[0]!==B.length-(5-r)) throw Error("nullity");
  if(r===5&&M[1]!==((101-512%101)%101))throw Error("determinant");
 }
}
```
