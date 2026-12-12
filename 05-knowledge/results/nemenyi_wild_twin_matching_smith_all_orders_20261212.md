# All-order Smith law for the wild matching-pair return

**Proved.** Take a balanced skew field on \(2m\) vertices over \(\mathbb Z_2\), with zero matching and all other entries odd. Fix a checkerboard base mod 4, and require invariance under the simultaneous swap of the two vertices of every matching pair. All nonunit finite Smith exponents are the exponents of a free alternating matrix of size \(m-1\), **shifted up by three**. There are \(2\lfloor m/2\rfloor\) unit factors, plus one forced zero factor outside the free matrix for even m and two for odd m. This extends [Cauchy's six-vertex obstruction](https://github.com/eliottcassidy2000/math/commit/860fae056a34cde8f21ac1b0ab275e77a8c4d993) and specifies the law at every order, not just the first missing digit. This is an odd-weight dyadic field model, not a claim about ±1 orientations or absolute shtukas.

## A unimodular change, not division into the two eigenspaces

After grouping all first twins and then all second twins, the matrix is
\[
 \begin{pmatrix}P+M&P-M\\P-M&P+M\end{pmatrix}.
\]
Here \(P,M\) are alternating m-by-m matrices with zero diagonal. The parity and base give \(P=2Q\), with \(Q{\bf1}=0\) by balance, and \(M_{ij}\equiv s_{ij}-P_{ij}\pmod4\) for the fixed odd checkerboard sign \(s_{ij}\). Conversely any balanced alternating Q and such an M are admissible. Thus Q is unconstrained except for balance, and the lifts of M after its prescribed residue do not enter the result.

Use, for each pair, its first basis vector and the **sum** of the two basis vectors. This is a unimodular basis. The new matrix is
\[
 A'=\begin{pmatrix}P+M&2P\\2P&4P\end{pmatrix}.
\]
For even m, both \(M\) and \(U=P+M\) are units as matrices, since modulo 2 they have zeros on the diagonal and ones everywhere else. Eliminate U by integral block congruence. The Schur block is
\[
 4P-4P U^{-1}P=4P U^{-1}M .
\]
The right multiplier is invertible over \(\mathbb Z_2\), so the Schur block has the same Smith factors as \(8Q\). In a basis whose last vector is \({\bf1}\), Q is congruent to its first \((m-1)\)-square principal block \(Q_0\) plus one zero. The first m−1 coordinate vectors together with \({\bf1}\) form such a basis even over \(\mathbb Z_2\).

## The odd case: saturate the radical before eliminating

For odd m the first \((m-1)\)-square block of M is invertible, so \(M v=0\) for a unique v with last entry 1. Indeed solve the first m−1 equations; the last then follows from alternation. Moreover \(v\equiv{\bf1}\pmod2\) by the binary kernel. In the displayed basis of A', the vectors \( (0,{\bf1})\) and \((2v,-v)\) are in its radical. They are not independent mod 2, so keeping just those two vectors would miss an integral relation. Replace the second by the half-sum
\[
 (v,({\bf1}-v)/2).
\]
This integral vector is again radical, since the coefficient ring has no 2-torsion. Together with \((0,{\bf1})\) and the first m−1 coordinates on each rail, it forms a unimodular basis (on the two last coordinates it has determinant a unit). It splits off two zero factors. The remaining matrix is precisely the same block form on \(P_0,M_0\), both leading square blocks of even size \(m-1\). The previous unit elimination now gives \(m-1\) unit factors and \(8Q_0\), as claimed.

## Distribution, and what the return forgets

Every entry above the diagonal of \(Q_0\) can be specified independently; \(Q{\bf1}=0\) determines the last row and column. Under Haar sampling they are independent Haar elements of \(\mathbb Z_2\). The number of Smith factors at exponent three is therefore precisely the rank of a uniform binary alternating form of dimension m−1. For m≥3 the probability that **every** nonunit exponent is ≥3+r is
\[
 2^{-r\binom{m-1}{2}}, \qquad r\ge0,
\]
counting zero factors as exponent infinity. This recovers the geometric minimum-exponent law at m=3. The entire shifted Smith law is independent of the higher difference-rail weights. Mod 2, pair-constant vectors are fixed by the swap; for odd m the extra kernel direction changes only by the global all-ones vector. Hence the trivial return action in the binary kernel quotient does not recover the three-power shift.

## Exact replay

The following JS function body compares ordinary modular Smith elimination on the full matrix against the claimed reduction modulo \(2^{18}\), on 1,500 deterministic controls across \(2\le m\le11\). Values at 18 denote zero at that precision.

```js

const K=18, mod=1n<<BigInt(K), mask=mod-1n;
const val=x=>{x&=mask;if(!x)return K;let n=0;while(!(x&1n)){x>>=1n;n++;}return n;};
const mat=n=>Array.from({length:n},()=>Array(n).fill(0n));
function put(A,i,j,x){A[i][j]=x;A[j][i]=-x;}
function snf(A){
 A=A.map(r=>r.map(v=>v&mask));const out=[];
 for(let a=0;a<A.length;a++){
  let i0=a,j0=a,v0=K;
  for(let i=a;i<A.length;i++)for(let j=a;j<A.length;j++){
   const v=val(A[i][j]);if(v<v0){i0=i;j0=j;v0=v;}
  }
  out.push(v0);if(v0===K)continue;
  [A[a],A[i0]]=[A[i0],A[a]];
  for(const r of A)[r[a],r[j0]]=[r[j0],r[a]];
  const u=A[a][a]>>BigInt(v0);let inv=1n;
  for(let l=0;l<5;l++)inv=(inv*(2n-u*inv))&mask;
  for(let i=a+1;i<A.length;i++){
   const c=(A[i][a]>>BigInt(v0))*inv;
   for(let j=a+1;j<A.length;j++)A[i][j]=(A[i][j]-c*A[a][j])&mask;
   A[i][a]=0n;
  }
 }
 return out;
}
let total=0, state=4251;
const rnd=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return BigInt((state>>>8)%63)-31n;};
for(let m=2;m<=11;m++)for(let it=0;it<150;it++){
 const Q=mat(m), M=mat(m), A=mat(2*m);
 for(let i=0;i<m-1;i++)for(let j=i+1;j<m-1;j++)put(Q,i,j,rnd()*(1n<<BigInt(it%4)));
 for(let i=0;i<m-1;i++)put(Q,i,m-1,-Q[i].reduce((a,b)=>a+b,0n));
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  const P=2n*Q[i][j], x=1n-P+4n*rnd();put(M,i,j,x);
  put(A,i,j,P+x);put(A,m+i,m+j,P+x);
  put(A,i,m+j,P-x);put(A,j,m+i,x-P);
 }
 const k=m-(m%2), W=Q.slice(0,m-1).map(r=>r.slice(0,m-1));
 const want=[...Array(k).fill(0),...snf(W).map(v=>Math.min(K,v+3)),...Array(2*m-k-(m-1)).fill(K)];
 const got=snf(A);
 if(String(got)!==String(want))throw Error([m,it,got,want].join(":"));
 total++;
}
return total;
```
