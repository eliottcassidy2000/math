# An integer-only, one-sided RH test at square cutoffs

The [logistic edge](anchored_zeta_square_dilation_one_sided_rh_edge_20261210.md) and [positive-weight square-gate area](riemann_one_sided_integer_area_positive_square_gate_weights_20261210.md) isolate the same half-line through different kernels. Taking a hard cutoff instead removes the exponential weights and lets the edge be read by **one integer comparison at each square**. The cost is a signed Möbius sum rather than Euler's all-positive area. It is a simple reformulation of the classical Mertens criterion, not a new claimed proof of RH.

For \(m\ge2\), let \(N=m^2\), \(D=\operatorname{lcm}(1,\ldots,N)\), and form
\[
 U=\sum_{n\le N}\mu(n)(D/n)^2,\qquad
 V=\sum_{n\le N}(D/n)^2 +D^2/N,\qquad
 R=UV-D^4.
\]
Fix either sign \(\eta\in\{1,-1\}\) once and for all. Then RH is equivalent to the following **integer-only** assertion: for every integer \(r\ge1\), at every sufficiently large integer \(m\) (depending on \(r\)),
\[
 \boxed{\qquad m^{3r}\max(0,\eta R)^r\ \le\ mD^{4r}.\qquad}
\]
There is no comparison against \(\pi\), no transcendental tail, and no condition on the other side of the error.

## Why the comparator has the right precision

Write \(S(X)=\sum_{n\le X}\mu(n)/n^2\) and \(Z_N=\sum_{n\le N}n^{-2}+1/N\). Integral comparison gives
\[
 0<Z_N-\zeta(2)<1/[N(N+1)].
\]
As \(|S(X)|\le\zeta(2)\), the rational discrepancy is
\[
 \frac{R}{D^4}=S(N)Z_N-1
 =\zeta(2)\big(S(N)-1/\zeta(2)\big)+O(N^{-2}).
\]
This error lies below the \(N^{-3/2}\) scale. Also the gap between \(m^2\) and \((m+1)^2\) is \(2m+1\): moving the cutoff within this gap changes \(S\) by at most \((2m+1)/m^4=O(m^{-3})\). Therefore either one-sided bound \(\eta R/D^4=O_\epsilon^{\rm upper}(m^{-3+\epsilon})\) at the squares is equivalent to the corresponding bound \(O_\epsilon^{\rm upper}(X^{-3/2+\epsilon})\) for \(S(X)-1/\zeta(2)\) on all real \(X\). Here the upper notation imposes no lower bound. Taking \(r\)-th powers of the positive part produces the displayed integer comparison. To remove the implicit constants, apply the power bound first with exponent slack \(1/(2r)\), then absorb the constant into the remaining factor \(m^{1/(2r)}\).

## Why one side suffices

Under RH, the [classical Mertens bound](https://sites.math.rutgers.edu/~zeilberg/EM18/TitchmarshZeta.pdf#page=190) \(M(X)=O_\epsilon(X^{1/2+\epsilon})\) gives \(S(X)-1/\zeta(2)=O_\epsilon(X^{-3/2+\epsilon})\) by summation by parts. Conversely, for \(\Re s>0\) its Mellin transform in the cutoff is
\[
 \int_1^\infty \big(S(X)-1/\zeta(2)\big)X^{-s-1}\,dX
   =\frac{1/\zeta(s+2)-1/\zeta(2)}{s}.
\]
The apparent pole at \(s=0\) is removable. If one of the signed upper bounds holds, subtract the signed centered tail from its envelope \(CX^{-\alpha}\), where \(\alpha<3/2\) can be arbitrarily close to \(3/2\). The result is nonnegative for large \(X\). Its Mellin integral, initially in a right half-plane, has the meromorphic continuation obtained by adding the envelope to the displayed transform (with the chosen sign) and subtracting an entire contribution from the fixed initial interval.

Any off-line zero with \(\Re\rho>1/2\) gives a nonreal pole at \(s=\rho-2\); choose \(\alpha>2-\Re\rho\). No real singularity exists for \(s>-\alpha\). In fact zeta has no positive real zero: for \(0<u<1\) this follows from the positive alternating eta series and the nonzero factor \(1-2^{1-u}\); for \(u>1\) it follows from the Euler product. A nonnegative Mellin integral with finite convergence abscissa must have a real singularity at that abscissa (Landau's argument). One elementary proof: center the Taylor series at a convergent real point. The coefficients of its expansion moving to the left are integrals of nonnegative multiples of \((\log X)^j/j!\). Analyticity at the real boundary would let a Taylor disk centered just to its right cross it, and summing those nonnegative coefficients would give actual convergence farther left, a contradiction. The off-line pole forces a convergence abscissa ahead of the envelope boundary, so the missing real singularity is impossible. The functional equation now gives RH.

## A counting interpretation and exact replay

On the finite divisibility poset \(\{1,\ldots,N\}\), the matrix \(I+T\) with \(T_{a,b}=\mathbf1_{a\mid b,\ a<b}\) is upper triangular. Its inverse is \(I-T+T^2-\cdots\); thus \(\mu(n)\) is the difference between even-length and odd-length strict divisibility chains from 1 to \(n\). The normalized \(U\) is a weighted version of that parity balance. The one-sided comparator is not asking all these signed differences to vanish; it asks only for the eventual bound on the specified integer after the positive normalization.


```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function grid(m){
 const N=m*m,mu=Array(N+1).fill(0);mu[1]=1;
 for(let i=1;i<=N;i++)for(let j=i+i;j<=N;j+=i)mu[j]-=mu[i];
 let L=1n;for(let n=1n;n<=BigInt(N);n++)L=L/gcd(L,n)*n;
 let A=0n,B=L*L/BigInt(N);
 for(let n=1;n<=N;n++){
  const k=(L/BigInt(n))**2n;A+=BigInt(mu[n])*k;B+=k;
 }
 return {A,B,L,D:A*B-L**4n};
}
function pass(m,r,sign){
 const {L,D}=grid(m),z=BigInt(sign)*D;
 if(z<=0n)return true;
 const m0=BigInt(m),r0=BigInt(r);
 return m0**(3n*r0)*z**r0<=m0*L**(4n*r0);
}
const small=[2,3,4,5,6].map(m=>Number(grid(m).D>0n)-Number(grid(m).D<0n));
if(small.join()!=='1,1,1,1,1'||grid(7).D>=0n)throw Error('small sign replay');

```
