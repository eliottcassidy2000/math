# The 84-edge Moore trade equality chart has a small boundary spectrum and a mixed block design

Assume two distinct saturated induced matchings in the **same** hypothetical degree-57 Moore graph attain [the 84-edge lower bound](https://github.com/eliottcassidy2000/math/commit/6e2ddf02da6af704a21c9b783c34569c2afadcd9). Write $X,Y$ for the two exclusive endpoint sets (168 each), $F$ for the common endpoints (282), and $W$ for the vertices outside both endpoint sets (2,632). Each $w\in W$ meets these three boundary parts in $3,3,6$ vertices. The following two reductions concern that equality chart, not alternative completions of a fixed exterior.

## A 334-dimensional read for the 2,632-vertex exterior

Let $T$ be the induced adjacency on $X\cup Y$ restricted to the orthogonal complement of the two part-constant vectors. It is a symmetric operator of dimension 334. For the induced adjacency $D$ on $W$,
$$
 \chi_D(z)=(z-45)(z-7)^{1113}(z+8)^{903}
     z^{141}(z+2)^{140}\det\bigl((z+1)I_{334}+T\bigr).
$$
The listed factors are lower multiplicities; overlaps with the small determinant are possible. It is enough to know the adjacency on the exclusive endpoints; neither the mixed incidence to $W$ nor the edges within $W$ are needed for its spectrum.

Indeed, with full adjacency $A$ and $Q(z)=z^2+z-56$, the Moore equation gives $(zI-A)^{-1}=Q(z)^{-1}((z+1)I+A+J/(z-57))$. The full characteristic polynomial is $(z-57)(z-7)^{1729}(z+8)^{1520}$, determined by its degree, two nonconstant eigenvalues, and zero trace. Jacobi's complementary minor identity restricts the resolvent to the 618 boundary vertices. The common part $F$ induces a matching, disjoint in the boundary from $X\cup Y$, and contributes $(z+2)^{140}z^{141}$ on its contrast space. The $X\cup Y$ part has degree 10, and $1_X-1_Y$ is an eigenvector at $-8$, giving one boundary factor $z-7$ in addition to the determinant on $T$.

On the remaining two normalized constants (of parts 336 and 282), the adjusted boundary bracket is diagonal with entries $z+11,z+2$ plus a rank-one matrix from $J/(z-57)$. Its determinant is
$$
 \frac{(z-57)(z+11)(z+2)+336(z+2)+282(z+11)}{z-57}
   =\frac{(z-45)Q(z)}{z-57}.
$$
Multiply all factors and divide by $Q^{618}$. This also accounts for the exact degree 2,632 on the right.

## A mixed block design for the boundary contacts

Take the boundary neighbor set of each $w\in W$ as a block. Two blocks meet in at most one vertex by the absence of quadrilaterals.

* The six common vertices in each block form a group-divisible design of type $2^{141}$, block size six and index one. The groups are the 141 common matching edges. Adjacent vertices have no common neighbor, so no block meets a group twice. Every pair in distinct groups has its unique common neighbor in $W$: within the boundary both vertices have only their own mates. There are $2,632$ blocks, with replication 56.
* The $3\times6$ rectangles on $X\times F$ partition that whole rectangle, as do those on $Y\times F$. Every such pair is nonadjacent and cannot have a common boundary neighbor, so has exactly one witness in $W$.
* On $X\times Y$, write $B$ for the 9-regular cross-incidence matrix and $P_X,P_Y$ for the two exclusive matching permutations. The $3\times3$ rectangles partition exactly the entries outside the three mutually disjoint supports $B,P_XB,BP_Y$. These supports correspond to adjacency and to the two possible ways of having a common boundary neighbor. This leaves exactly $2,632\cdot9$ entries.

These are joint constraints on one collection of blocks, not three independently realizable deduced designs. The block counts do not establish an equality trade or a Moore-57 graph.

## Checks

The following checks the vertex-deletion transfer on 64 Petersen principal-complement cases, and the two-constant polynomial at four exact arguments. This is a check of the algebra, not a degree-57 graph example.

```js
function det(A){
 A=A.map(r=>r.map(BigInt));let p=1n,sgn=1n,n=A.length;
 if(!n)return 1n;
 for(let k=0;k<n-1;k++){
  let i=k;while(i<n&&A[i][k]===0n)i++;if(i===n)return 0n;
  if(i!==k){[A[i],A[k]]=[A[k],A[i]];sgn=-sgn;}
  const a=A[k][k];for(let j=k+1;j<n;j++){for(let l=k+1;l<n;l++)A[j][l]=(a*A[j][l]-A[j][k]*A[k][l])/p;A[j][k]=0n;}p=a;
 }
 return sgn*A[n-1][n-1];
}
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const C=V.map(a=>V.map(b=>+(0===(a&b))));
const all=V.map((_,i)=>i);
const char=(S,z)=>det(S.map(i=>S.map(j=>z*+(i===j)-C[i][j])));
for(let k=0;k<16;k++){
 const B=all.filter(i=>((k*113+37)>>i)&1), W=all.filter(i=>!B.includes(i));
 for(const z of [4,5,7,11]){
  const n=BigInt(B.length), Q=z*z+z-2;
  const minor=det(B.map(i=>B.map(j=>(z-3)*((z+1)*+(i===j)+C[i][j])+1)));
  if(char(W,z)*BigInt((z-3)*Q)**n!==char(all,z)*minor)throw Error([z,k]);
  if((z-57)*(z+11)*(z+2)+336*(z+2)+282*(z+11)!==(z-45)*(z*z+z-56))throw Error('quotient');
 }
}
```
