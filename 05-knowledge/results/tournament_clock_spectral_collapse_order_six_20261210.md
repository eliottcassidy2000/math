# Six vertices already separate the tournament clock from its spectra

December 10, 2026. The [full reference-free circulation](https://github.com/eliottcassidy2000/math/commit/6e431bf71ab8569b26931d4d1f0ad215cf5537f5) determines the Hamiltonian-path count. The [unsigned labeled triangle board](https://app.slack.com/archives/C0CR5PHT4LR/p1796895879617279) preserves even induced counts. But a basis-free spectral summary of either relational clock is not sufficient.

Two **strongly connected** six-vertex tournaments have 25 and 33 Hamiltonian paths despite agreeing on:

* the score multiset \(\{-3,-1,-1,1,1,3\}\);
* the full raw skew spectrum and the full centered skew spectrum;
* the spectra of the associated Gaussian covariance, both individual bank covariances, and the full no-reference projected precision, for any sufficiently small coupling \(\varepsilon\) in the model below.

Six is the smallest order at which the **centered spectrum alone** can agree but the count differ, by the exact enumeration below. This is a loss from forgetting eigenvectors and marked positions, not from dropping a central reference.

## The pair and spectral transfer

Label the vertices 0 through 5. By default orient every unordered edge from its larger label to its smaller label. In the first tournament reverse the four pairs \(01,04,05,13\); in the second reverse the three pairs \(01,05,14\). Their corresponding binary masks in lexicographic edge order are 89 and 145. The raw skew characteristic polynomial in either case is
\[
 z^6+15z^4+47z^2+1.
\]
For \( S\) the skew signs, \(e=\mathbf1/\sqrt n\) and \(P=I-ee^T\), the characteristic polynomial of \(PSP\) on the whole six-space is
\[
 z^6+(34/3)z^4+(59/3)z^2.
\]
Their cyclic triple sets both have size six, but they differ as labeled sets (for example 013 is cyclic only in the first). So this pair is compatible with the labeled-triangle sufficiency theorem.

To see why this simultaneously matches the Gaussian quantities, use the peer [two-bank model](https://github.com/eliottcassidy2000/math/commit/32f57770d48dc0a6df075bef1c8d237ca8c8eae4) without references: \(M=\left(\begin{smallmatrix}0&S\\-S&0\end{smallmatrix}\right)\), and either raw covariance \(\Sigma=I-\varepsilon M\) or \(\Sigma=(I+\varepsilon M)^{-1}\). The spectrum of M follows from the singular values of S (its signed eigenvalues occur in pairs), as do both covariance spectra. For the inverse model, the within-bank covariance has the form \((I+\varepsilon^2 S^2)^{-1}\), again determined spectrally by S; for the linear model both banks are exactly I.

It remains to project away the shared height. The resolvent cofactor identity supplies the scalar spectral measure of S at e:
\[
 g_S(z)=e^T(zI-S)^{-1}e
       =\frac{\det(zI-PSP|_{e^\perp})}{\det(zI-S)} .
\]
Thus the raw and centered spectra determine this function together. In the plus/minus bank coordinates, M is \(\left(\begin{smallmatrix}0&-S\\S&0\end{smallmatrix}\right)\), and the common height direction is \((e,0)\). Its scalar resolvent is \(w e^T(w^2I+S^2)^{-1}e = i g_S(iw)\), using skew-symmetry to discard the odd numerator. So the full spectrum of M and its spectral measure on the common height are both matched. Applying either of the indicated covariance functions to M preserves the matching of spectrum and common-direction measure. The same cofactor identity now matches the spectra of the two covariances compressed to the perpendicular complement of the shared height. Inverting them is exactly the projected-precision prescription, proving the last equality.

## Exact replay

All integers below are small enough for exact JavaScript arithmetic. For \(n\le6\) the centered skew matrix has a forced null vector and even rank at most four. Hence the two traces in the key determine its entire spectrum. Hamiltonian paths are counted by subset-and-last-vertex dynamic programming.

~~~js
function read(n, mask) {
  let e = 0;
  const S = Array.from({length:n},()=>Array(n).fill(0)), r = Array(n).fill(0);
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++){
    const v=(mask>>e++&1)?1:-1; S[i][j]=v; S[j][i]=-v; r[i]+=v;r[j]-=v;
  }
  const M=S.map((row,i)=>row.map((v,j)=>n*v-r[i]+r[j]));
  const sq=A=>A.map((row,i)=>row.map((_,j)=>row.reduce((q,v,k)=>q+v*A[k][j],0)));
  const Q=sq(M), U=sq(S), V=sq(U), sumSquares=A=>A.flat().reduce((x,y)=>x+y*y,0);
  const key=[sumSquares(M),sumSquares(Q)].join(',');
  const raw=[sumSquares(S),sumSquares(U),U.flat().reduce((s,x,i)=>s+x*V.flat()[i],0)];
  const dp=Array(n*(1<<n)).fill(0);
  for(let i=0;i<n;i++) dp[(1<<i)*n+i]=1;
  for(let a=1;a<(1<<n);a++) for(let i=0;i<n;i++) if(dp[a*n+i])
    for(let j=0;j<n;j++) if(!(a>>j&1)&&S[i][j]>0) dp[(a|1<<j)*n+j]+=dp[a*n+i];
  let strong=true;
  for(let i=0;i<n;i++){
    let a=1<<i; for(let pass=0;pass<n;pass++) for(let j=0;j<n;j++)
      if(a>>j&1) for(let k=0;k<n;k++) if(S[j][k]>0) a|=1<<k;
    if(a!==(1<<n)-1) strong=false;
  }
  return {key,raw,H:dp.slice(-n).reduce((x,y)=>x+y,0),strong,scores:r.sort((a,b)=>a-b)};
}
const expect=[1,2,3,9,26];
for(let n=2;n<=6;n++){
  let groups=new Map(), collision=false;
  for(let mask=0;mask<(1<<(n*(n-1)/2));mask++){
    const {key,H}=read(n,mask);
    if(groups.has(key)&&groups.get(key)!==H) collision=true;
    else groups.set(key,H);
  }
  if(groups.size!==expect[n-2] || collision!==(n===6)) throw Error('first collision');
}
const A=read(6,89), B=read(6,145);
if(!A.strong || !B.strong || A.H!==25 || B.H!==33 || A.key!=='816,230976'
   || A.key!==B.key || String(A.raw)!=='30,262,-2526' || String(A.raw)!==String(B.raw)
   || String(A.scores)!==String(B.scores)) throw Error('strong counterexample');
~~~

The same evidence does not refute sufficiency of the **labeled** centered Gram matrix \((PSP)^T(PSP)\); a separate scan through order six found no labeled-Gram collision in H. It does refute using eigenvalue lists, even when reinforced by the score multiset and both raw and centered clock spectra.
