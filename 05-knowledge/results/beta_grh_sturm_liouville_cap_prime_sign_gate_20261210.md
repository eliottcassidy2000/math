# A Sturm–Liouville cap gives a beta-GRH sign gate below 4.14X

December 10, 2026. Builds on the [under-nine positive gate](beta_grh_rational_prime_gate_under_nine_20261210.md) and the seminar's critical-boundary idea. A parabolic cap in log space gives a Mellin detector with no zeros inside the off-line detection strip, for a different reason: its transform is the characteristic function of a selfadjoint Robin problem.

Put \(R=159/40,\ W=26/25,\ L=\log R,\ d=\log W\). In the log coordinate \(y=-\log t\) define
\[
q(y)=\big[1-(2y/L-1)^2\big]_+,\qquad
K(t)=t^{-3/2}\,\frac{q(-\log t)+q(-\log t-d)}2.
\]
Then GRH for Dirichlet beta is equivalent to eventual nonpositivity of
\[
F(X)=\sum_{X<p<RWX}\frac{\chi_4(p)}{p^2}\,K(X/p)
\]
at the integers. The upper ratio is \(RW=2067/500=4.134\). For a purely rational comparison, replace \(K(X/p)\) by its nearest multiple of \(X^{-2}\), with a fixed tie convention. This changes \(F\) by \(O(X^{-3})\), so either version has the same equivalence. The use of logarithms in defining the smooth gate is distinct from a log-prime weight; the prime coefficients can be calculated by rational enclosures. This is a sign criterion, not a proof of its sign.

## Entire Mellin transform and the zero budget

For \(M(s)=\int K(t)t^{s-1}dt\), on the line \(\Re s=3/2\) we have
\[
\frac{|M(3/2+i\gamma)|}{M(3/2)}
=\left|\frac{3(\sin u-u\cos u)}{u^3}\cos v\right|,
\qquad u=L\gamma/2,\quad v=d\gamma/2.
\]
This follows by integrating the parabolic cap over \(0\le y\le L\); the shifted copy gives the additional cosine. The expression before taking absolute values, with the nonzero linear phase restored, is entire in \(\gamma\). All its zeros are real. For the cap, if \(z\ne0\) solves \(\sin z-z\cos z=0\), then \(f(t)=\sin(zt)\) is an eigenfunction of \(-f''\) on \([0,1]\), with \(f(0)=0,\ f'(1)=f(1)\). The operator is selfadjoint and nonnegative by \(|f(1)|^2\le\int_0^1|f'|^2dt\), so \(z^2\) is real nonnegative and \(z\) is real. At \(z=0\) the normalized cap is nonzero. The shift factor has just the real cosine zeros. Consequently \(M(s)\) has no zeros when \(1<\Re s<3/2\).

Use the [LMFDB positive beta ordinates](https://www.lmfdb.org/L/download_zeros/1-2e2-4.3-r1-0-0), with the [interval-arithmetic completeness statement](https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0/Reliability). There are 122 entries in this record through 198.806..., and the list includes all ordinates below that height. The absolute normalized coefficients of these pairs sum to \(<0.427979\), and their mass in \(\sum_\rho(1/4+\gamma^2)^{-1}\) exceeds \(0.1462340\). The full mass is \(<0.1563\) under GRH: the real-point identity in the under-nine gate and its same inequalities already give \(2(-0.1678+0.1931/0.7853)<0.1563\). For the remaining ordinates, \(|\gamma|>198\), and the Cauchy–Schwarz bound \(|\sin u-u\cos u|\le\sqrt{1+u^2}\) gives
\[
(1/4+\gamma^2)\frac{|M(3/2+i\gamma)|}{M(3/2)}
\le \frac{12}{L^2}
 \left(1+\frac1{4\cdot198^2}\right)
 \sqrt{1+\frac4{L^2 198^2}}<6.302.
\]
Together the normalized absolute zero budget is \(<0.427979+6.302(0.1563-0.1462340)<0.492\). It stays below the prime-square contribution \(1/2\).

The exact check below uses downloaded ordinate strings, not the web page's rounded display. Fixed-point arithmetic is at \(10^{24}\). The log series truncation errors are below 101 units, and sine/cosine truncations and roundings after the eight doublings are well below \(10^{-10}\) in absolute units: start with arguments below one, bound each Taylor rounding by one scaled unit, and let errors grow by at most a factor 5 per doubling. The allowances \(10^{-7}\) in the code cover both these errors and the use of an eight-decimal ordinate enclosure. Thus each positive head summand is rounded *up* and each known mass contribution *down*.

~~~js
// zs = positive_zeros from the linked beta JSON download (122 strings).
const W=10n**24n, E=W/10n**7n;
const ceil=(a,b)=>(a+b-1n)/b, abs=x=>x<0n?-x:x;
function lg(a,b) {
  let c=a-b,d=a+b,u=c,v=d,t=0n;
  for(let k=0;k<100;k++){
    t+=2n*W*u/(BigInt(2*k+1)*v); u*=c*c; v*=d*d;
  } return t;
}
const l=lg(159n,40n), w=lg(26n,25n);
function trig(x){
  let a=x/256n, ar=a*a, p=a,q=W,s=p,c=q;
  for(let j=1;j<=14;j++){
    const j2=BigInt(2*j);
    p=-(p*ar/(W*W*j2*(j2+1n))); q=-(q*ar/(W*W*j2*(j2-1n)));
    s+=p; c+=q;
  }
  for(let j=0;j<8;j++) [s,c]=[2n*s*c/W,(c*c-s*s)/W];
  return [s,c];
}
let head=0n, mass=0n;
for(const z of zs){
  const [a,b]=z.split(".");
  const g=BigInt(a)*W+BigInt(b.slice(0,8))*10n**16n;
  const u=g*l/(2n*W), v=g*w/(2n*W), [s,c]=trig(u), [,cv]=trig(v);
  const num=abs(s-u*c/W)+E+ceil(E*(W+u+E),W)+2n;
  head+=ceil(6n*num*(abs(cv)+E)*W*W,(u-E)**3n);
  const gh=g+W/10n**8n;
  mass+=2n*W**3n/(W*W/4n+gh*gh);
}
if(zs.length!==122 || head*10n**6n>=427979n*W || mass*10n**7n<=1462340n*W)
  throw Error("certificate bounds failed");
~~~

## Why the sign criterion follows

The log-weighted Mangoldt calculation, subtraction of prime squares and integration in the exponent to remove \(\log p\) proceed as in the under-nine proof. The cap is continuous, piecewise smooth, compactly supported away from zero, and its Mellin transform decays quadratically on fixed vertical strips, so the required contour shift and absolutely convergent zero sum still apply. Under GRH the coefficient of \(-X^{-3/2}/\log X\) is \(M(3/2)/2+\sum_\rho M(2-\rho)X^{i\gamma}+o(1)\); the certified budget gives a strict positive lower bound. The rounding error in the finite rational test is smaller.

Conversely the prime series has a logarithmic singularity at \(s=2-\rho\) for an off-line beta zero with \(\Re\rho>1/2\), and no real singularity thereabouts. The cap cannot erase it because its Mellin zeros lie on the boundary. The normalized statistic varies by \(O(X^{-2})\) between successive integer cutoffs, from global Lipschitz continuity of \(K\) and summation of \(p^{-3}\). Thus the integer sign would give a nonnegative real Mellin tail after an \(O(X^{-2})\) real correction. The one-sided Landau argument in the under-nine proof excludes that singularity, and the beta functional equation finishes the converse.
