# Dense twist-invisible Pollock masks have paired interior defects

2026-12-10. The [six-state invisible-mask language](https://github.com/eliottcassidy2000/math/commit/73f2ad0a5fa8b1a53c7749939506003fe038c369) counts all safe masks. Counting by the number of retained sites instead exposes a close-packing law: the loss occurs in paired interior defects, giving polynomial rather than exponential counts at fixed deficit. At fixed interior densities a three-state transfer yields the exact entropy and counting prefactor. This concerns invisibility of the Frobenius model, not integer Pollock representations.

## Exact two-parameter counting

For a binary mask with \(z\) zeros, write the \(M=z+1\) runs of ones between them, allowing length zero. Avoiding 111 forces every run length \(a_i\) into \(\{0,1,2\}\). The other forbidden patterns \(11(0101)^j1\), \(j\ge1\), are exactly two runs of length 2 enclosing an odd positive number of runs of length 1. Thus an invisible mask is a run string avoiding \(2\,1^{2j-1}\,2\). A run of length zero resets the guard.

Write \(D=\sum_i(2-a_i)\) for run deficit and \(C_{M,D}\) for the count. At mask length \(n\) and weight \(w\), \(M=n-w+1\) and \(D=2n+2-3w\). The bivariate generating function is
\[
 \sum_{M,D\ge0}C_{M,D}x^M y^D=\frac{G(x,y)}{1-xy^2G(x,y)},\qquad
 G(x,y)=\frac1{1-xy}+
 \frac{x}{(1-xy)^2}\frac1{1-x/(1-x^2y^2)} .
\]
The empty run string is included formally. A zero-free segment either has no 2 or has arbitrary leading and trailing ones, with even strings of ones between its 2's. This gives \(G\); separate any number of such segments by zero runs.

## Close packing

The maximum weight is \(\lfloor(2n+2)/3\rfloor\). For \(n=3m+2\) there is exactly one maximizing mask (all runs 2). For \(n=3m+1\) there are two when \(m\ge1\) (a single run of length 1 at either end). For \(n=3m\) there are \(2(m+1)\) when \(m\ge2\) (one zero-length run anywhere, two adjacent length-one runs, or length-one runs at both ends). The exceptions \(n=0,1,3\) give counts \(1,1,3\).

At any fixed \(D\), \(C_{M,D}\) is eventually polynomial in \(M\), of degree \(k=\lfloor D/2\rfloor\) with leading term
\[
 \begin{cases}
 2^k M^k/k!, & D=2k,\\
 2^k(k+2)M^k/k!, & D=2k+1.
 \end{cases}
\]
Indeed separate exceptional symbols 0 and 1 into consecutive blocks in the run string. Any interior block, bracketed by 2's, must cost at least two deficit units: at cost two it is \(0\) or \(11\), and at cost three it is \(01\) or \(10\) (three ones would be illegal between 2's). End blocks can cost one. Fix the actual blocks and let \(j\) be the number of internal ones. If \(\ell\) is the total length of the exceptional blocks, the \(j+1\) nonempty strings of 2's give \(\binom{M-\ell-1}{j}\) placements. There are finitely many block choices for fixed \(D\); for large \(M\) at least one 2 occurs. For \(D=2k\), leading degree comes from \(k\) cost-two blocks. For \(D=2k+1\), also spend one unit either at one of the two ends or by upgrading one of the \(k\) interior blocks to cost three, giving \(2^{k+1}+k2^k\) choices.

## Interior entropy and prefactor

Use three states: no 2 since the last zero run, an even number of ones after the last 2, or an odd number. Weighted by \(y^D\) the matrix is
\[
 T(y)=\begin{pmatrix}y+y^2&1&0\\ y^2&1&y\\ y^2&y&0\end{pmatrix}.
\]
Start in the first state and accept all states. Define \(\lambda(y)=\rho(T(y))\), \(\psi(t)=\log\lambda(e^t)\). If \(D/M\) stays in a compact subinterval of \((0,2)\), let \(y>0\) solve \(\psi'(\log y)=D/M\). Then
\[
 C_{M,D}\sim
 \frac{c(y)\lambda(y)^M y^{-D}}{\sqrt{2\pi M\,\psi''(\log y)}},
 \qquad
 c(y)=\frac{(e_1^tR)(L^t\mathbf1)}{L^tR}>0
\]
for right and left Perron vectors \(R,L\). The entropy per run at deficit density \(\delta\) is \(\log\lambda(y)-\delta\log y\); at original mask retained density \(\alpha\) multiply it by \(1-\alpha\) and take \(\delta=(2-3\alpha)/(1-\alpha)\).

Indeed the transfer is primitive at every \(y>0\). The Perron values are simple and locally analytic. Under the finite-volume \(y\)-weighted law, conditional on the state path, every first-state self-loop has two independent label choices of weights \(y,y^2\), with distinct deficits. Such loops occur with positive frequency in expectation. Thus total variance grows at least linearly, and differentiating the Perron expansion gives \(\psi''>0\). The slopes at the two ends are 0 and 2, from \(\lambda(y)\to1\) as \(y\downarrow0\) and \(\lambda(y)\asymp y^2\) as \(y\to\infty\). This gives uniqueness of the positive saddle. Off angle zero modulo \(2\pi\), \(T(ye^{i\theta})\) has spectral radius strictly below \(\lambda(y)\), by the strict triangle inequality in the first diagonal and the irreducible majorant. The coefficient integral thus has a single saddle with the stated Gaussian prefactor from Taylor expansion of the Perron root. This is uniform on compact positive \(y\)-ranges. In particular there is no span-two prefactor: paired cheapest defects do not preclude isolated cost-three choices at positive density.

The characteristic equation is \((\lambda-y-y^2)(\lambda^2-\lambda-y^2)-y^2\lambda-y^3=0\). Thus \(\lambda(y)=1+2y^2+2y^3+O(y^4)\) at zero, giving entropy per run near close packing
\[
 \frac{\delta}{2}\log(1/\delta)
  +\frac{\delta}{2}(1+\log 4)+O(\delta^{3/2}).
\]
This is an expansion of the fixed-density rate, not a claim of uniformity of the Gaussian prefactor down to fixed deficit.

## Enumeration replay

~~~js
const T=[[0,0,1],[0,2,1],[0,1,-1]];
for(let M=1;M<=9;M++){
 const hist=Array(2*M+1).fill(0),dp=Array.from({length:3},()=>Array(2*M+1).fill(0));
 function go(a){
  if(a.length<M){for(let x=0;x<3;x++)go(a+x);return;}
  if(!/2(?:11)*12/.test(a))hist[[...a].reduce((d,x)=>d+2-Number(x),0)]++;
 }
 go(""); dp[0][0]=1;
 let u=dp;
 for(let j=0;j<M;j++){
  const v=Array.from({length:3},()=>Array(2*M+1).fill(0));
  for(let s=0;s<3;s++)for(let d=0;d<=2*j;d++)for(let a=0;a<3;a++)
   if(T[s][a]>=0)v[T[s][a]][d+2-a]+=u[s][d];
  u=v;
 }
 if(hist.join()!==hist.map((_,d)=>u.reduce((v,row)=>v+row[d],0)).join())throw Error("transfer");
 if(M>=3&&(hist[0]!==1||hist[1]!==2||hist[2]!==2*M))throw Error("boundary");
}
~~~
