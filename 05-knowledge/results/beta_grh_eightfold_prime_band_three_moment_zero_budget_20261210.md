# Beta GRH has a positive rational sign gate on the eightfold prime band

The [26-fold compact gate](beta_grh_compact_positive_prime_band_sign_20261210.md) used a single completed-beta zero moment. Two more derivatives at the same **real right-half-plane point** bound the whole oscillatory budget more tightly, with no numerical locations of zeros. Use the rational knots
\[
 (\lambda_0,\lambda_1,\lambda_2,\lambda_3)=(1,23/10,121/20,8),
 \qquad
 a_i=\frac{\prod_{j\ne0}(1-\lambda_j)}{\prod_{j\ne i}(\lambda_i-\lambda_j)} .
\]
Define \(k(t)=\sum_i a_i(1-\lambda_i/t)_+^2\) and
\[
 F_0(X)=\sum_{X<p<8X}\chi_4(p)p^{-2}k(p/X).
\]
Then beta GRH is equivalent to \(F_0(X)\le0\) for every sufficiently large integer \(X\). Under beta GRH the comparison is strictly negative with margin \(8\cdot10^{-5} X^{-3/2}/\log X\), eventually. This is a criterion, not an unconditional proof of the sign.

## Three positive moments from real derivatives

On beta GRH let \(\rho=1/2+i\gamma\) range over all nontrivial zeros with multiplicity. Put \(x=(3/2)^2+\gamma^2\) and \(S_j=\sum_\rho x^{-j}\). Let \(D(s)=\Lambda'(s)/\Lambda(s)\) for the completed beta function. The even Hadamard product about \(1/2\), pairing \(\gamma,-\gamma\), gives at \(s=2\)
\[
 D=\tfrac32 S_1,\qquad
 D'=S_1-\tfrac92 S_2,\qquad
 D''=-9 S_2+27 S_3.
\]
There is no zero at the center: the alternating real beta series is strictly positive for positive real arguments. The real quantities on the left are
\[
 \begin{aligned}
 D&=1-(\gamma_{\!E}+\log\pi)/2+\beta'/\beta,\\
 D'&=\pi^2/8-1+\beta''/\beta-(\beta'/\beta)^2,\\
 D''&=2-\tfrac74\zeta(3)+\beta'''/\beta
       -3\beta'\beta''/\beta^2+2(\beta'/\beta)^3 ,
 \end{aligned}
\]
where beta and its derivatives are evaluated at 2 and \(\gamma_{\!E}\) is Euler's constant. These formulas follow by differentiating the gamma and conductor factors; the digamma and polygamma values at \(3/2\) follow from their half-integer series.

The rational enclosures below prove
\[
 S_1<0.15207,\qquad S_2<0.001676,\qquad S_3>0.0000372.
\]
For each zero, its conjugate contributes another copy to \(S_2\), so \(u=1/x\le\sqrt{S_2/2}<0.029\). On \(0\le u\le0.029\),
\[
 \frac1{(1+4u)(1+10u)}\le1-\frac{21}2u
\]
because the difference after multiplication is \(u(3.5-107u-420u^2)\ge0\). Thus Cauchy–Schwarz gives the absolute beta-kernel zero budget
\[
 \sum_\rho |B(2-\rho,3)|
 =\sum_\rho\frac{2u^{3/2}}{\sqrt{(1+4u)(1+10u)}}
 \le2\sqrt{S_1(S_2-10.5S_3)}<0.028 .
\]
The old one-moment method paid the worst allowed discount at each zero; the new inequality pays a weighted discount certified by a separate moment.

## Gate and dominance checks

The four coefficients are a normalized third divided difference with reversed sign. Thus \(k(t)>0\) exactly on \(1<t<8\): it is proportional to the quadratic B-spline there with the truncated quadratic normalization. In particular \(\sum a_i\lambda_i^j=0\) for \(j=0,1,2\) cancels the complete far tail. Put \(M(s)=\sum_i a_i\lambda_i^{-s}\). Exact rational evaluation gives \(\sum_{i>0}|a_i|/\lambda_i<0.999\); hence \(M(s)\ne0\) throughout \(\Re s\ge1\). Rational square-root brackets give \(M(3/2)>0.58339\), \(\sum_i |a_i|\lambda_i^{-3/2}<1.58386\). For example for each \(\lambda_i\) use the enclosing adjacent multiples of \(10^{-7}\) for \(\sqrt{\lambda_i}\), found by comparison of their squares with \(\lambda_i\).

The main prime-square coefficient is \(8M(3/2)/105\); the absolute oscillation budget is at most \(0.028\sum_i|a_i|\lambda_i^{-3/2}\). Their difference exceeds \(0.0001006\) by the displayed rational bounds. The earlier compact-gate argument now applies unchanged: integrate the log-weighted formula against \(du\) using \(1/\log p=\int_0^\infty p^{-u}\,du\); the leading continuous and absolutely summed oscillatory coefficients acquire \(1/\log X\) and the uniform errors are smaller. This yields the stated strict margin.

Conversely the Mellin transform has multiplier \(B(s,3)M(s)\) times the prime Dirichlet series of \(\chi_4\), up to the initial interval. In \(1<\Re s<3/2\), the prime-power subtraction is holomorphic, and an off-line zero produces a nonreal logarithmic singularity of the latter prime series. The multiplier cannot hide it by the bound on \(M\); the real axis has no corresponding singularity since the beta function is positive there. The same Landau argument as in the [original sign test](beta_grh_squared_prime_tail_eventual_sign_20261210.md) therefore rules out an eventual upper sign in the presence of such a zero. Passing from integer to real cutoffs costs \(O(X^{-2})\) since the fixed compact squared-tail gate has derivative of that order. The one-sided Landau argument absorbs this error well past the detection strip.

## Rational replay of the real moments

The following BigInt replay returns lower and upper bounds at scale \(10^{18}\) for \(\beta(2),\beta'(2),\beta''(2),\beta'''(2)\). Positive logarithm terms are rounded down. After 24 terms of \(2\operatorname{atanh}(a/b)\), with \(0\le a/b\le1/3\), the remaining tail is less than \(10^{-18}\), so 25 units cover all truncations. Alternation bounds each beta tail by its first omitted term (all the differentiated positive magnitudes decrease from \(2n+1\ge5\)).
```js

const W=10n**18n,N=32768;
function ceil(a,b){return (a+b-1n)/b}
function subLog(a,b){let u=a,v=b, s=0n;for(let r=0;r<24;r++){s+=2n*W*u/(v*BigInt(2*r+1));u*=a*a;v*=b*b;}return s;}
const L2=subLog(1n,3n);
function logBounds(n){const m=Math.floor(Math.log2(n)),p=2**m;
const l=BigInt(m)*L2+subLog(BigInt(n-p),BigInt(n+p));return [l,l+25n*BigInt(m+1)];}
const L=Array(4).fill(0n),U=Array(4).fill(0n);
for(let i=0;i<=N;i++){const n=2*i+1,[a,b]=logBounds(n),d=BigInt(n)**2n;
for(let j=0;j<4;j++){const den=j===0?d:d*W**BigInt(j-1);const l=j===0?W/d:a**BigInt(j)/den;const u=j===0?ceil(W,d):ceil(b**BigInt(j),den);
if(i===N){if((i+j)%2===0)U[j]+=u;else L[j]-=u;}
else if((i+j)%2===0){L[j]+=l;U[j]+=u;}else {L[j]-=u;U[j]-=l;}}}

console.log(L.map(String), U.map(String));
```

The resulting intervals are
\[
\begin{array}{c|rr}
 &\text{lower}\times10^{18}&\text{upper}\times10^{18}\\
\beta &915965594060787329&915965594293643629\\
\beta'&81580734825564277&81580737407696303\\
\beta''&-74415226754310256&-74415198117841297\\
\beta'''&60831940429843257&60832258018552512
\end{array}
\]
For substitution one can use \(3.14159265358<\pi<3.14159265360\), \(1.14472988584<\log\pi<1.14472988586\), \(0.57721566489<\gamma_{\!E}<0.57721566491\), and \(1.2020569028<\zeta(3)<1.2020569036\). These follow respectively from Machin's arctangent identity and alternating remainder, the above logarithm series after scaling, Euler–Maclaurin for \(H_{16}\) with its next-term bound, and the partial sum of \(n^{-3}\) through 65536 with integral remainder bounds. Substitution yields conservative intervals \(0.152061671<S_1<0.152061674\), \(0.001674688<S_2<0.001674696\), and \(0.000037266<S_3<0.000037282\), stronger than needed.
