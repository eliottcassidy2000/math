# A linear bank for exact two-tournament matrix identity tests

[Gauss's two-product theorem](https://github.com/eliottcassidy2000/math/blob/5d81d13926340be2b4e03427f2c9ef73e52183a5/05-knowledge/results/gauss_tiling_matrix_reference_and_dyadic_tournament_tomography_20261212.md) uses a base tournament and its single-edge reversals to span the whole integral matrix algebra by products of exactly two genuine adjacency matrices. The reference bank can shrink from $1+\binom m2$ tournaments to **$m+1$** on $m\ge3$ labels. The construction uses a star and one leaf chord; the two entries unavailable from the star alone are exact integral obstructions.

Let $T_{ij}=1$ for $i<j$ on labels $0,\ldots,m-1$. Keep $T$ and the reversals of the $m-1$ edges incident to $0$. Their two-product span is exactly
\[
 \{X\in M_m(\mathbb Z):X_{0,1}=0,\ X_{m-1,0}=0\}.
\]
Adding the reversal of the single arc $1\to m-1$ recovers both missing units. Consequently all separately multilinear matrix identities over arbitrary commutative coefficient rings can still be tested on products from this linear bank. This is a claim about labeled matrix inputs and signed linear combinations, not about replacing those inputs with unlabeled isomorphism classes.

## Proof

Put $D_i=E_{i0}-E_{0i}$, the difference of the flip at $0i$ and $T$ for $1\le i<m$. All length-two expressions in $T,D_i$ expand integrally in actual length-two products; conversely all bank products expand in those expressions. Direct multiplication gives
\[
\begin{aligned}
 D_iD_j&=-E_{ij}-[i=j]E_{00},\\
 TD_i&=E_{00}+\sum_{1\le k<i}E_{k0},\\
 D_iT&=\sum_{1\le k<m}E_{ik}-\sum_{i<k<m}E_{0k}.
\end{aligned}
\]
The first two formulas give the entire leaf-to-leaf submatrix, $E_{00}=TD_1$, and the anchor column through row $m-2$. The third, after removing the leaf entries and taking consecutive differences, gives the anchor row from column 2 onward. All these expressions have zero entries at $(0,1)$ and $(m-1,0)$, as does $T^2$. This proves the exact integral span. Let $S=E_{m-1,1}-E_{1,m-1}$ be the additional leaf reversal difference. Then $D_{m-1}S=-E_{0,1}$ and $S D_1=E_{m-1,0}$. The endpoint pairing resembles the [star-core peeling in the archive](https://github.com/eliottcassidy2000/math/blob/aa65973f4ec17120f1c4f5007dd5e4171b23c008/01-canon/theorems/THM-391-lrc-zero-branch-star-core-peeling.md), but here the two boundary units are explicitly determined.

Any bank of size $b$ offers at most $b^2$ products, so the unconstrained minimum is either $m$ or $m+1$. At $m=3$ all 56 three-element banks fail already modulo two, so the minimum is 4. At $m=4$ the minimum is 4: the four upper-bit codes $8,32,52,57$ (lexicographic pairs, least significant bit first) give product determinant $-1$. No minimum is asserted at higher orders beyond these two possibilities.

## Replay

```js
const ids=n=>Array.from({length:n},(_,i)=>i);
function T(n,z){
 const A=ids(n).map(()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[j][i]=1-(A[i][j]=z&1);z>>=1}
 return A;
}
const prod=(A,B)=>A.flatMap(row=>B[0].map((_,j)=>row.reduce((s,w,i)=>s+w*B[i][j],0)));
const products=B=>B.flatMap(A=>B.map(C=>prod(A,C)));
function rank2(P){
 const H=new Map();
 for(const r of P){
  let v=r.reduce((z,x,i)=>z|BigInt(x&1)<<BigInt(i),0n);
  while(v){const k=v.toString(2).length;if(H.has(k))v^=H.get(k);else{H.set(k,v);break}}
 }
 return H.size;
}
function det(P){
 const A=P.map(row=>row.map(BigInt));
 let s=1n,b=1n;
 for(let k=0;k<A.length-1;k++){
  if(!A[k][k]){
   const j=A.findIndex((r,i)=>i>k&&r[k]!==0n);if(j<0)return 0n;
   [A[k],A[j]]=[A[j],A[k]];s=-s;
  }
  const q=A[k][k];
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)
   A[i][j]=(A[i][j]*q-A[i][k]*A[k][j])/b;
  for(let i=k+1;i<A.length;i++)A[i][k]=0n;
  b=q;
 }
 return s*A.at(-1).at(-1);
}
for(let n=3;n<=12;n++){
 const A=ids(n).map(i=>ids(n).map(j=>+(i<j)));
 function flip(i,j){const C=A.map(r=>[...r]);C[i][j]^=1;C[j][i]^=1;return C}
 const B=[A,...ids(n).slice(1).map(i=>flip(0,i))];
 const S=products(B);
 if(S.some(r=>r[1]||r[(n-1)*n])||rank2(S)!==n*n-2||
    rank2(products([...B,flip(1,n-1)]))!==n*n)throw Error(n);
}
let scanned=0,max=0;
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++){
 scanned++;max=Math.max(max,rank2(products([i,j,k].map(x=>T(3,x)))));
}
if(scanned!==56||max!==8||det(products([8,32,52,57].map(x=>T(4,x))))!==-1n)throw Error("small optimum");
```
