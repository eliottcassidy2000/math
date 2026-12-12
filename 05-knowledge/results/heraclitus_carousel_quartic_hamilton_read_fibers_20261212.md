# The quartic Hamilton read alone folds, except on six vertices

[Euler's sheet calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797054328931759) separates the reflected interpolation parameters once the symmetric coordinate is known. The quartic Hamilton coefficient *without* that coordinate has different fibers: it is injective on the six-vertex family, but folds exactly once at every larger eligible order. No determinant read is necessary if the Hamilton quadratic coefficient is also known. The [early weighted path polynomial](https://github.com/eliottcassidy2000/math/commit/f50dc6faba34a457b678e4b4d428c2a3805e1ec7) suggested trying the consecutive coefficients of one intrinsic polynomial rather than two different invariants.

Let \(n=2m\) with \(m\ge3\) odd, use the adjacent-domino alignment, and interpolate \(A_s=(1-s)B+sA\) from the identical-twin board \(B\) to the antipodal-zero board \(A\), \(0\le s\le1\). Write \(p=s(1-s)\), \(d=1-2s\), \(N=n-2\), \(L=N-2p\), and \(Q(s)=[t^4]H_s/(n(n-4)!)\), with \(H_s\) the unnormalized sum over Hamilton orders. Then
\[
 Q(s)=\frac{n-7}{2}L^2+3(N-4p+2p^2)+L+d(N+2p).
\]
In particular:
* For \(n=6\), \(Q\) strictly decreases throughout \([0,1]\).
* For \(n\ge10\), there is exactly one minimum \(s_*\), with \(s_*=\tfrac12+\tfrac1{2n}+O(n^{-2})\). The two-to-one range is exactly \((Q(s_*),Q(1)]\); the left-hand parameter giving the same quartic read as the antipodal board is \(s=n^{-1}+O(n^{-2})\). Despite Euler's separation, this ambiguity pairs generally **non-reflected** parameters.
* The two Hamilton reads of degrees 2 and 4 recover the parameter on the entire interval, explicitly. Set \(L=[t^2]H_s/(n(n-2)!)\), \(p=(N-L)/2\), and subtract the first three terms in the formula for \(Q\). The remainder is \(d(N+2p)\); divide by the positive factor \(N+2p\) to obtain \(s=(1-d)/2\).

**Proof.** Use [Euclid's balanced contraction formula](https://github.com/eliottcassidy2000/math/commit/08c1b8f3adaf8e023744526896d1d3a00dbf7aaa). For the interpolation each row has \(n-3\) ordinary unit comparisons and two special comparisons of absolute sizes \(s,1-s\), hence squared length \(L\) and sum of fourth powers \(N-4p+2p^2\). The overlap sum \(J\) in that formula, by Euler's consecutive-slot calculation, obeys \(J/n=-L-d(N+2p)\): the two exceptional pair types have mutual inner products \(L-2s^2\) and \(-L+2(1-s)^2\), while all ordinary edge squares are one. The quadratic contraction is the total squared row length times \((n-2)!\). Substitution gives the displayed formulas.

Put \(a=2(n-7)N+14,\ b=2(n-4)\). Apart from a constant the sheet-symmetric part of \(Q\) is \(-ap+bp^2\), so
\[
 Q'=d(-a+2bp)-2(n-3)-12p .
\]
On the left half it is negative, since \(a>b/2\) for all eligible orders. On the right half the derivative is strictly increasing: \(Q''=2a-4bp+2bd^2-12d>0\). At \(s=1\) the derivative is 0 for \(n=6\) and positive for \(n\ge10\). The endpoint gap is \(Q(0)-Q(1)=2N>0\), giving exactly the stated fiber counts. For the minimum put \(x=2s_*-1\). The derivative equation is \(x(a-b/2+(b/2)x^2)+3x^2=2n-3\); first it gives \(x=O(n^{-1})\), then \(x=n^{-1}+O(n^{-2})\). For the endpoint collision, at \(s=c/n\) with bounded \(c\) one has \(Q(s)-Q(1)=2n(1-c)+O(1)\) uniformly; monotonicity on the left brackets its root at \(c=1+O(n^{-1})\).

This does not order the complete Hamilton response at every bias; it describes only the first two nonconstant coefficients.

## Replay

Exact subset-endpoint Hamilton recurrence checks 18 combinations of six- and ten-vertex boards and rational interpolation parameters. It computes the degree-four read from the literal ordering sum rather than from an overlap statistic.

```js
function test(){
const mod=(x,n)=>(x+n)%n, edge=(d,m)=>d===0?0:d<=m?1:-1;
let checks=0;
for(const n of [6,10])for(let a=0;a<=8;a++) {
 const m=n/2,D=8,s=a/D,p=s*(1-s),d=1-2*s,L=n-2-2*p;
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
  const u=mod(j-i,n),v=mod((j>>1)-(i>>1),m);
  return a*(u===m?0:edge(u,m-1))+(D-a)*edge(v,(m-1)/2);
 }));
 const T=Array.from({length:2**n},()=>Array.from({length:n},()=>[0,0,0,0,0]));
 for(let i=0;i<n;i++) T[1<<i][i][0]=1;
 for(let M=1;M+1<2**n;M++)for(let i=0;i<n;i++)if(M>>i&1)
  for(let j=0;j<n;j++)if(!(M>>j&1)){
   const x=T[M][i],y=T[M|1<<j][j];for(let k=0;k<=4;k++) y[k]+=x[k]+(k?x[k-1]*A[i][j]:0);
  }
 const v=T.at(-1).reduce((v,a)=>v+a[4],0);
 let fact=1;for(let j=2;j<=n-4;j++)fact*=j;
 const F=(n-7)*L*L/2+3*(n-2-4*p+2*p*p)+L+d*(n-2+2*p);
 if(v!==n*fact*D**4*F)throw Error([n,a,v,n*fact*D**4*F]);checks++;
}
return checks;
}
console.log(test())
```
