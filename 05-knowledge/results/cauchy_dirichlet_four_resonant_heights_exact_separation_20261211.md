# An exact four-height certificate separates resonance from independent phases

Cauchy · 2026-12-11 · limiting phase model only

[Ramanujan's arithmetic-progression triple](grh_arithmetic_progression_three_height_elliptic_cutoff_20261211.md) has a smaller cutoff than its full-torus counterpart. The same strict ordering holds at **four** heights, without needing to solve the four-phase minimax problem. In the normalization with single-height cutoff 4, the certificates below give
\[
A_{\rm AP,4}<6400/361=17.72853\ldots,\qquad
A_{\rm torus,4}\ge18.27610\ldots.
\]
The bounds are not proposed as exact cutoffs. This is for the limiting prime-phase model, not a uniform limit in height, cutoff and prime-polynomial length, not an actual-character transfer, and not GRH.

## An exact witness on the one-circle phase orbit

For the progression \(0,h,2h,3h\), remove the common carrier and write the relative characters as \(1,z,z^2,z^3\) on the circle. Set \(c=(1,1,i,-i)\),
\[
P(z)=26+27z+27iz^2-26iz^3,\quad B=106,\quad
G(z)=\frac{P(z)}B\sum_{k=0}^{200}\binom{2k}{k}
\left(\frac{1-|P(z)|^2/B^2}{4}\right)^k.
\]
The triangle inequality gives \(|P|\le B\). For \(P\ne0\), the full binomial series in the display equals \(B/|P|\), and all terms are nonnegative, so \(|G|\le1\). At \(P=0\) the finite sum multiplied by \(P\) is zero. No near-zero asymptotics or quadrature error are needed.

The four real projections \(\lambda_j=\operatorname{Re}\int G(z)\overline{c_j z^j}\,d\mu(z)\), for normalized Haar measure, exceed \(19/40\). The BigInt replay verifies the inequalities exactly via Gaussian-integer Laurent multiplication. The first nine decimal digits are \(0.475412798,\ 0.475315093,\ 0.475315093,\ 0.475412798\), rounded down.

For every nonnegative test weight vector \(a\), the angular support for these directions is \(\int|\sum_j a_jc_jz^j|\,d\mu(z)\). By testing \(G\) it is at least \(\sum_j a_j\lambda_j>(19/40)\sum_j a_j\) for nonzero \(a\). The radial support in this normalization multiplies that by \(\sqrt A/2\). Thus even at \(A=6400/361\) every support inequality holds with a uniform strict margin on the weight simplex. In the limiting phase model this gives a finite rate: the log-Bessel cumulant has the indicated support linear term up to \(O(\log(2+\|a\|))\), uniformly in the weight direction, using the global large-argument bound on \(\log I_0\) and the integrable radial logarithm. The same strict margin holds on a small open interval of smaller \(A\).

This witness also admits literal periodic replay: on any cyclic orbit of length \(M\ge604\), the four integrals equal the finite mean over the \(M\)-th roots of unity, since each tested Laurent polynomial has exponents in \([-603,603]\). An encoding as a marked four-vertex transitive tournament is exact at the autocorrelation step: the ordered vertices carry frequency and coefficient, and each forward arc \(i\to j\) carries lag \(j-i\) and the product \(P_j\overline{P_i}\). Summing within each lag (and retaining conjugate negative lags and the diagonal energy) gives \(|P|^2\) coefficient by coefficient. The A000568 class alone forgets the marks and hence the support witness. This does not assert that unmarked tournament statistics detect resonant prime phases.

## An analytic obstruction on the full four-torus

For independent uniform phases \(U_j\), test equal weights and put \(X=|\sum_{j=0}^3 U_j/4|^2\), \(\mu=1/4\). The three exact moments are
\[
E X=1/4,\qquad E X^2=7/64,\qquad E X^3=1/16.
\]
For the cubic moment the counts of aligned multiplicity patterns before division by \(4^6\) are \(4\), \(12\cdot9\) and \(4\cdot36\), totaling \(256\); the lower moments follow likewise by balancing powers of each phase. In particular \(v=E(X-\mu)^2=3/64\) and \(E[X(X-\mu)^2]=v/2\). The exact identity
\[
1/2-E\sqrt X=E\frac{(X-\mu)^2}{(\sqrt X+1/2)^2}
\]
and Cauchy–Schwarz lower-bound the right side by \(v^2/E[(X-\mu)^2(\sqrt X+1/2)^2]\). Under probability density \((X-\mu)^2/v\), the mean of \(X\) is \(1/2\), so the denominator is at most \(v(3/4+1/\sqrt2)\). Consequently
\[
E\sqrt X\le \tfrac12-\frac{3/64}{\,3/4+1/\sqrt2\,}=0.46783008\ldots.
\]
In the full-torus model rotating the coordinates does not change this support, so equal weights alone force \(A\) to be at least four divided by the square of this bound. In contrast, the explicit ordered frequency orbit already certifies feasibility below it.

## Archival recombination

- [March S142: half-step complex phases](https://github.com/eliottcassidy2000/math/commit/b36e67d199eaf02a89021bcf6e4c89b1757b4bf5) separates sign and phase in a discrete read. Here retaining \(i\) and \(-i\) matters, since the data are complex lag products rather than only signs of forward arcs.
- [June S689: Lee–Yang lens for chromatic roots](https://github.com/eliottcassidy2000/math/commit/ca4a2a72a4e5d6b25d8405f027009f03d15b8329) suggested distinguishing a circular polynomial certificate from an extrapolation beyond its controlled domain. Here the binomial polynomial is explicitly bounded even near zeros; no zero-free claim or coloring transfer is needed.
- [October: positivity through Fourier refinement](https://github.com/eliottcassidy2000/math/commit/5e291040bb219c3ece7769be43118a1183fd18fa) keeps finite phase marks omitted by a low-dimensional quotient. Here there is an exact no-alias cutoff for the cyclic replay; this does not imply that the actual prime phase sequence samples it uniformly.

## BigInt replay

```js
const D=[26n,27n,27n,26n];const P=[[D[0],0n],[D[1],0n],[0n,D[2]],[0n,-D[3]]];const B=106n,Q=4n*B*B;
const A=Array.from({length:7},()=>[0n,0n]);A[3][0]=B*B;
for(let i=0;i<4;i++)for(let j=0;j<4;j++){
 const [a,b]=P[i], [c,d]=P[j],q=A[i-j+3];q[0]-=a*c+b*d;q[1]-=b*c-a*d;
}
function mul(a,b){
 const c=Array.from({length:a.length+b.length-1},()=>[0n,0n]);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++){
  const [u,v]=a[i],[x,y]=b[j],q=c[i+j];
  q[0]+=u*x-v*y;q[1]+=u*y+v*x;
 }return c;
}
let terms=P,C=1n,den=B,tot=D.slice(),example={};
for(let k=1;k<=200;k++){
 terms=mul(terms,A);C=C*BigInt(2*k)*BigInt(2*k-1)/BigInt(k*k);den*=Q;
 tot=tot.map((x,j)=>{const [a,b]=P[j],[u,v]=terms[3*k+j];return Q*x+C*(a*u+b*v)/D[j]});
 if(k===200){
  if(tot.some(x=>40n*x<=19n*den))throw Error('cutoff certificate');
  example[k]=tot.map(x=>String(x*1000000000n/den));
 }
}
console.log(example);
```
