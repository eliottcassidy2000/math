# A Poisson parity window at Pollock mask close packing

2026-12-10. The [fixed-deficit and fixed-density laws](https://github.com/eliottcassidy2000/math/commit/abbd6deff72206f32870c098ba5e6e1fc5b7bf33) leave an intermediate region where the paired interior defects still determine the leading count, but cost-three defects first begin to occur. That transition is on the cube-root scale. It yields different even and odd prefactors and, in a uniformly chosen mask on that scale, a Poisson law conditioned on parity. Here invisible means the two Frobenius twists have the same retained-observation law.

Let \(M\) be the number of runs and \(D\) the run deficit (a run of length \(a\in\{0,1,2\}\) costs \(2-a\)). Write \(C_{M,D}\) for the number of invisible masks as in the fixed-density note. Put \(D=2k+r\), \(r\in\{0,1\}\), and suppose \(k/M^{1/3}\to a\in(0,\infty)\). Define
\[
 y=\sqrt{k/(2M)},\qquad \mu=a^{3/2}/\sqrt2.
\]
Then
\[
 \frac{C_{M,2k+r}}{((2M)^k/k!)\,y^{-r}}
 \longrightarrow
 \begin{cases}
 \cosh\mu,&r=0,\\
 \sinh\mu,&r=1.
 \end{cases}
\]
An internal defect block is a maximal block of run symbols different from 2, bracketed by 2's. At this scale, with probability tending to one all defect blocks are internal and have cost 2 or 3. The number of cost-three blocks converges to a \(\operatorname{Poisson}(\mu)\) random variable conditioned to have parity \(r\). The factor \(M^{1/3}\) comes from \(M y^3\asymp1\), not the order-\(M y^2\) of the paired defects.

## Counting at two simultaneous saddles

The weighted run-count polynomial is \(Q_M(w)=e_1^t T(w)^M\mathbf1\) for the three-state transfer of the preceding note. At zero this transfer has a simple eigenvalue 1 and two eigenvalues 0. For small complex \(w\), its simple eigenvalue and scalar amplitude satisfy
\[
 \log\lambda(w)=2w^2+2w^3+O(w^4),\qquad c(w)=1+O(w).
\]
Consequently \(Q_M(w)=c(w)\lambda(w)^M+O(\eta^M)\) uniformly on a small disk, with \(\eta<1\) from a fixed contour around the other eigenvalues. On \(|w|=y\), \(M y^4=o(1)\) and \(2M y^3\to\mu\). Replacing \(Q_M(w)\) by \(\exp(2M w^2+2M w^3)\) incurs an error \(o(1)\exp(k\cos(2\arg w)) + O(\eta^M)\), uniformly. The integral of the first envelope is \(O(e^k/\sqrt k)\), by the quadratic decay around angles zero and \(\pi\). Thus the coefficient error is \(o((2M)^k y^{-r}/k!)\) by Stirling.

For a term with \(j\) cubic factors the quadratic-factor count must be \(s=(2k+r-3j)/2\ge0\), with \(j\equiv r\bmod 2\). The contribution from the exponential, divided by \(((2M)^k/k!)y^{-r}\), is
\[
 \frac{(2M y^3)^j}{j!}\ \frac{(k)_{(3j-r)/2}}{k^{(3j-r)/2}}.
\]
The second factor tends to one for fixed admissible \(j\) and is bounded by one. Summing the limiting series gives the two hyperbolic functions; the other parity cancels between the two close-packing saddles. The derivation only claims fixed \(a>0\), not a relative odd-deficit asymptotic uniformly as \(a\to0\).

## Which masks account for the count?

For each fixed \(j\) of parity \(r\), use exactly \(s\) internal defect blocks of cost two, each \(0\) or \(11\), and \(j\) internal blocks of cost three, each \(01\) or \(10\). Take no end defects. There are \(\binom{s+j}{j}2^{s+j}\) type-and-label choices. For any such choice with total block length \(\ell\), the \(s+j+1\) nonempty strings of 2's can be assigned lengths in \(\binom{M-\ell-1}{s+j}\) ways. Here \(\ell=O(k)\) and \(k^2/M=o(1)\), so this binomial is \((1+o(1))M^{s+j}/(s+j)!\), uniformly over those choices. It gives exactly the same limiting contribution \(\mu^j/j!\) on the normalization above. The contributions for all fixed \(j\) sum to the previously established whole-count limit. By letting the range of \(j\)'s grow after taking \(M\to\infty\), no mass can remain for end defects or more expensive block types. Dividing by the respective hyperbolic normalizer proves the conditional Poisson law.

## Numerical replay

This raises the transfer as a truncated polynomial matrix, weighting degree \(d\) by \(y^d\) at the outset to avoid overflow. For \(M=k^3\) the two target constants are \(\cosh(1/\sqrt2)\) and \(\sinh(1/\sqrt2)\). At \(k=10,20,40,80\) the even ratios are about \(1.188,1.223,1.242,1.251\) and the odd ratios \(0.833,0.804,0.787,0.778\).
~~~js
function ratios(M,k){
 const D=2*k+1,y=Math.sqrt(k/(2*M));
 const Z=()=>Array.from({length:3},()=>Array.from({length:3},()=>new Float64Array(D+1)));
 function mul(A,B){
  const C=Z();
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let h=0;h<3;h++)
   for(let a=0;a<=D;a++)if(A[i][h][a])for(let b=0;a+b<=D;b++)
    C[i][j][a+b]+=A[i][h][a]*B[h][j][b];
  return C;
 }
 let T=Z(),I=Z();
 for(let i=0;i<3;i++)I[i][i][0]=1;
 T[0][0][1]=y;T[0][0][2]=y*y;T[0][1][0]=1;
 T[1][0][2]=y*y;T[1][1][0]=1;T[1][2][1]=y;
 T[2][0][2]=y*y;T[2][1][1]=y;
 while(M>0){if(M%2)I=mul(I,T);M=Math.floor(M/2);if(M)T=mul(T,T);}
 let b=1;for(let j=1;j<=k;j++)b*=k/j;
 return [D-1,D].map(d=>I[0].reduce((a,r)=>a+r[d],0)/b);
}
for(const k of [10,20,40,80])console.log([k,ratios(k**3,k)]);
~~~
