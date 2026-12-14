# Square-zero completion compresses a single spectral adjacency read

**PROVED.** A marked \(n\times n\) binary board A can be kept as an induced principal block and read back from **one** characteristic polynomial using at most \(n^2+n\) added vertices, instead of \(n^3\) for the [one-spine, all-transfer-entry read](https://github.com/eliottcassidy2000/math/commit/fea85c96db945772c35762ca6c33765df300d980). More precisely, \(tk+\operatorname{rank}_{\mathbb F_2}(A^2)\) added vertices recover the \(t\times k\) marked *adjacency* rectangle, and taking all ports recovers the whole board and hence its original open transfer. Only coefficient parities are read. This is a different tradeoff from the exact polynomial-valued, partial-transfer problem. Marked port names are retained, as in the [matrix-halves Atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md).

## The square-zero completion cost is exact

Over any field let \(W=V/\ker A^2\), \(\pi:V\to W\), and write \(A^2=E\pi\). The kernel is A-invariant, so A induces an operator \(\bar A\) on W. The matrix
\[
 C=\begin{pmatrix} A&-E\\ \pi&-\bar A\end{pmatrix}
\]
squares to zero: \(AE=E\bar A\), \(\pi A=\bar A\pi\), and \(\pi E=\bar A^2\) follow immediately from the quotient and surjectivity of \(\pi\). The extension has dimension \(\operatorname{rank}(A^2)\). Conversely, if a square-zero completion has off-diagonal blocks U,V and m extra coordinates, its original upper-left block in the square is \(A^2+UV=0\), so \(\operatorname{rank}(A^2)\le m\). This proves optimality **for the square-zero completion step**, not a global minimum for arbitrary spectral encoders. In characteristic two all entries of the completion have binary representatives, so it is an actual binary adjacency chart with A unchanged on the original vertices. The rank statement permits diagonal entries at auxiliary vertices. If a loopless chart is demanded and A is loopless, the simpler completion with all four blocks A is also loopless and uses n extra vertices.

## Contiguous bands, despite overlapping constant terms

Reduce the completed binary board modulo 2. Since \(C^2=0\), its reciprocal characteristic polynomial is 1 and its resolvent is \(I+zC\). The only unknown marked coefficient in each original-original entry is now \(zA_{a_i b_j}\). Write the source labels \(a_i\) for \(0\le i<t\), and sinks \(b_j\) for \(0\le j<k\), with no repetition within each list; the lists may overlap.

Add one spine \(u_0\to\cdots\to u_{tk-1}\). Enter it from \(b_j\) at \(u_{(k-1-j)t}\), and exit to \(a_i\) from \(u_{(k-1)t+i}\). The unique return path has length \(2+i+tj\), and all routes share \(u_{(k-1)t}\). The rank-one determinant identity of the [shared-spine proof](https://github.com/eliottcassidy2000/math/commit/fea85c96db945772c35762ca6c33765df300d980), now reduced mod 2, says
\[
 g(z)=1+\sum_{i,j} z^{2+i+tj}
       \bigl(\mathbf 1_{a_i=b_j}+zA_{a_i b_j}\bigr)
       \quad\text{in }\mathbb F_2[z].
\]
Subtract the known constant-transfer terms for coincident ports all at once. The next \(tk\) consecutive coefficients are precisely the marked bits. No n-wide band is required; the formerly overlapping terms are now known rather than unknown. Reading the ordinary integer characteristic coefficients and then reducing them mod 2 gives exactly this polynomial, since determinant commutes with coefficient reduction.

This keeps the [matrix-halves distinction between a marked read and a global unmarked invariant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md). A partial marked rectangle alone does not recover the undisplayed adjacency or its long walks. The parity lift is not a square-zero completion over the integers or a claim about unaugmented tournament spectra.

## Exact replay over the binary field

The completion below uses a basis of the image of A², is dimension-minimal, and is checked on every board of sizes 1–3. The spectral check independently expands the determinant in characteristic two as a subset permanent, with polynomial bits packed into an integer. All original ports are used in that check, including overlapping marks.

~~~js
const M=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((s,v,k)=>s^(v&B[k][j]),0)));
const zeros=(n,m)=>Array.from({length:n},()=>Array(m).fill(0));
function complete(A){
 const n=A.length,S=M(A,A);
 const col=(T,j)=>T.reduce((s,R,i)=>s|(R[j]<<i),0);
 const D=new Map([[0,0]]),X=[];
 for(let j=0;j<n;j++){
  const u=col(S,j);if(D.has(u))continue;
  const b=1<<X.length;X.push(u);
  for(const [v,c] of [...D])D.set(v^u,c|b);
 }
 const r=X.length,E=A.map((_,i)=>X.map(x=>x>>i&1));
 const F=zeros(r,n),G=zeros(r,r),AE=r?M(A,E):[];
 for(let j=0;j<n;j++){const c=D.get(col(S,j));for(let i=0;i<r;i++)F[i][j]=c>>i&1;}
 for(let j=0;j<r;j++){const c=D.get(col(AE,j));if(c===undefined)throw Error("invariance");for(let i=0;i<r;i++)G[i][j]=c>>i&1;}
 return A.map((row,i)=>row.concat(E[i])).concat(F.map((row,i)=>row.concat(G[i])));
}
function polynomial(A){
 const n=A.length,P=new Uint32Array(1<<n),pc=new Uint8Array(1<<n);P[0]=1;
 for(let s=1;s<pc.length;s++)pc[s]=pc[s>>1]+(s&1);
 for(let s=0;s<P.length-1;s++)if(P[s]){
  const i=pc[s];for(let j=0;j<n;j++)if(!(s>>j&1)){
   P[s|1<<j]^=(i===j?P[s]:0)^(A[i][j]?P[s]<<1:0);
  }
 }
 return P.at(-1);
}
let checked=0,spectral=0;
for(let n=1;n<=3;n++)for(let b=0;b<1<<(n*n);b++){
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>b>>(i*n+j)&1)),C=complete(A);
 if(M(C,C).some(r=>r.some(Boolean)))throw Error("square");
 checked++;
 if(n===3&&(b%29)!==0)continue;
 const q=C.length,G=zeros(q+n*n,q+n*n);
 for(let i=0;i<q;i++)for(let j=0;j<q;j++)G[i][j]=C[i][j];
 for(let j=0;j<n*n-1;j++)G[q+j][q+j+1]=1;
 for(let j=0;j<n;j++){G[j][q+(n-1-j)*n]=1;G[q+(n-1)*n+j][j]=1;}
 let want=1;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  if(i===j)want^=1<<(2+i+n*j);
  if(A[i][j])want^=1<<(3+i+n*j);
 }
 if(polynomial(G)!==want)throw Error("spectral read");
 spectral++;
}
if(checked!==530||spectral!==36)throw Error([checked,spectral]);
~~~
