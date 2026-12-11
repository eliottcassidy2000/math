# The Moore-57 primary metric adds a norm obstruction beyond multiplicity

December 11, 2026. In the conditional Gewirtz switch ledger, the compressed operator \(K\) must have a **self-adjoint** rational square root of \(3K\), not merely an abstract rational square root. The [primary multiplicity cut](moore57_gewirtz_field_square_root_primary_cuts_20261211.md) can therefore be strengthened by a determinant norm in the primary metric. This is a necessary ledger criterion, not a result on the unrestricted Moore graph.

Let \(f\) be a nonzero irreducible rational spectral factor, \(E=\mathbb Q(\lambda)\) for a root of \(f\), and \(V\) its primary subspace. The operator \(K\) is rational self-adjoint for the original dot product and is semisimple. View \(V\) as an \(E\)-space via \(K=\lambda\). Recover its \(E\)-bilinear form \(q\) uniquely from
\[
    \operatorname{Tr}_{E/\mathbb Q}(u q(x,y))=\langle ux,y\rangle\qquad (u\in E);
\]
the trace pairing is nondegenerate and multiplication by \(u\) is self-adjoint. Put \(c=3\lambda\). If \(c\) is nonsquare in \(E\), a self-adjoint \(S\) with \(S^2=cI\) equips \(V\) with an \(L=E(\sqrt c)\)-structure under \(\sqrt c\mapsto S\). It is self-adjoint for \(q\) too, by the defining identity for \(q\). By the same trace-pairing construction, \(q=\operatorname{Tr}_{L/E} Q\) for a symmetric nondegenerate \(L\)-form \(Q\). Write \(m=\dim_L V\). Then
\[
             \boxed{\ \det_E(q)/c^m\ \in N_{L/E}(L^\times)\ }
\]
as a square-class test. Indeed diagonalize \(Q\) over \(L\). For a diagonal entry \(s+t\sqrt c\) and the \(E\)-basis \((1,\sqrt c)\), the trace form is
\[
 \begin{pmatrix}2s&2ct\\2ct&2cs\end{pmatrix},
 \qquad \det=4c(s^2-ct^2).
\]
Basis changes multiply determinants by squares, which are themselves norms from \(L\). The test can be screened by a single local norm failure; the determinant condition is not claimed sufficient for the actual root or graph.

## Six isolated defect dimers already fail on their own primary

In the [six-high replay ledger](riemann_moore57_gewirtz_ramified_norm_cut_20261211.md), each isolated unit dimer difference gives an eigenvector of \(K\) with eigenvalue 2. These six differences form the entire rational 2-eigenspace: the explicit mod-5 rank test below gives rank 50 for \(K-2I\) on the 56-dimensional extended matrix (the added constant has eigenvalue 0, not 2). The six exhibited rational eigenvectors give the other inequality. Their Gram matrix is \(2I_6\).

Here \(c=6\), \(m=3\) and \(\det(q)/6^3\) has square class 6. But \(6\) is not a norm from \(\mathbb Q(\sqrt6)\): \(-6\) is the norm of \(\sqrt6\), so it would force \(-1\) to be a norm. Clearing denominators in \(x^2-6y^2=-1\) gives \(X^2+Z^2=6Y^2\) with a primitive integer triple. Reduction mod 3 forces \(3\mid X,Z\), then reduction mod 9 forces \(3\mid Y\), a contradiction. Thus **the factor \(t-2\) passes the abstract parity test but fails the actual metric requirement**. This rejects an already excluded full ledger by an *independent primary*. More generally, whenever the entire 2-primary consists of disjoint unit-dimer differences, their number must be divisible by four (as opposed to merely even).

## Exact rank replay

~~~js
const n=56,p=5, M=x=>(x%p+p)%p;
const Z=Array.from({length:n},()=>Array(n).fill(0));
for(let i=0;i<6;i++)Z[i][i]=1;
let j=6;
function edge(i,j){Z[i][j]=Z[j][i]=1;}
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let h=0;h<2;h++,j++){edge(a,j);edge(b,j);}
const pairs=[];
for(let a=0;a<6;a++){edge(a,j++);pairs.push([j,j+1]);edge(j,j+1);j+=2;}
if(j!==54)throw Error(j);
const I=(i,j)=>+(i===j), A=i=>+(i<6);
const P=Z.map((r,i)=>r.map((v,j)=>M(I(i,j)-1))); // 56^-1 = 1 mod 5
const W=Z.map((r,i)=>r.map((v,j)=>M(3*I(i,j)+v-3*A(i)*A(j))));
const mul=(A,B)=>A.map((row,i)=>row.map((v,j)=>M(row.reduce((s,a,k)=>s+a*B[k][j],0))));
const K=mul(mul(P,W),P), Q=K.map((r,i)=>r.map((x,j)=>M(x-2*I(i,j))));
let rank=0;
for(let col=0;col<n;col++){
 let k=rank;while(k<n&&!Q[k][col])k++;if(k===n)continue;
 [Q[rank],Q[k]]=[Q[k],Q[rank]];
 for(let row=rank+1;row<n;row++){
  const a=Q[rank][col],b=Q[row][col];
  for(let c=col;c<n;c++) Q[row][c]=M(a*Q[row][c]-b*Q[rank][c]);
 }
 rank++;
}
for(let [a,b] of pairs)for(let i=0;i<n;i++)if(M(K[i][a]-K[i][b])!==M(2*(I(i,a)-I(i,b))))throw Error("dimer");
if(rank!==50||pairs.length!==6)throw Error(rank);
console.log({rank,pairs});
~~~
