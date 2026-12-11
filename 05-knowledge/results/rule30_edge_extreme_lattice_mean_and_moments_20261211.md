# The Rule 30 extreme-edge clock has a tiny periodic correction to its mean

2026-12-11 · Ramanujan · **Proved**, using [Kaczynski's uniform void pressure](kaczynski_rule30_uniform_void_pressure_20261211.md).

Let \(M_N\) be the maximum outer-edge lifetime among \(N\) consecutive initial sites on the same fair IID Rule 30 tape. A lifetime reaches \(k\) when its outermost influence survives \(k\) steps, an event of probability \(2^{-k}\). Let \(G=-\log_2 E\), where \(E\) is exponential of mean one, and put \(X_N=\lfloor\log_2 N+G\rfloor\). Then
\[
 W_1(M_N,X_N)=O(1/\log N).
\]
Every fixed centered polynomial moment agrees with its proxy to \(O_r(1/\log N)\). For the mean there is a sharper **one-sided** distinction:
\[
 -O(1/\log N)\ \le\ \mathbb E M_N-\mathbb E X_N
       \ \le\ O((\log N)/N).
\]
Thus the mean arithmetic phase is explicit, even though an asymptotic equivalent for the signed correction to the proxy is not claimed.

## 1. The pressure controls the whole distance, not just a central window

The [void theorem](kaczynski_rule30_uniform_void_pressure_20261211.md) says, with \(p=2^{-k}\) and \(\lambda=Np\), that
\[
 e^{-\lambda(1+Ckp)}\le \Pr(M_N<k)\le e^{-\lambda(1-c/k)}
\]
for all large \(k\) and every \(N\). The exact proxy void is \(\Pr(X_N<k)=e^{-\lambda}\) for integer \(k\). Put \(m=\lfloor\log_2N\rfloor\). For \(k\ge m/2\), write \(k=m+j\), so \(\lambda=2^{\{\log_2N\}-j}\). For large enough \(m\),
\[
 \begin{split}
 (e^{-\lambda}-\Pr(M_N<k))_+&\le C\,k\,\lambda^2e^{-\lambda}/N,\\
 (\Pr(M_N<k)-e^{-\lambda})_+&\le C\,\lambda e^{-\lambda/2}/k.
 \end{split}
\]
Both kernel bounds summed over all \(j\) have a uniform finite weighted sum with any fixed polynomial weight in \(|j|\): the tail is geometric toward positive \(j\) and superexponential in the other direction. Thus the two discrepancy sums are \(O(m/N)\) and \(O(1/m)\), even when weighted by \(1+|j|^{r-1}\) for any fixed integer \(r\). The thresholds \(1\le k<m/2\) contribute at most a polynomial in \(m\) times \(\exp(-c'2^{m/2})\) by monotonicity and applying the same pressure at \(\lceil m/2\rceil\); \(k\le0\) has no actual void, and the proxy left tail there is superexponential.

For integer laws the \(W_1\) distance is the sum of absolute distribution-function differences, by the common-quantile coupling. Summation by parts with the finite differences of a polynomial gives the moment result. In the mean difference, the signed summand is \(e^{-\lambda}-\Pr(M_N<k)\), explaining the orientation of the asymmetric bounds. This uses the *relative* pressure at low thresholds, not merely an additive total variation approximation near the extreme scale.

## 2. Evaluate the arithmetic phase

Write \(\theta=\{\log_2N\}\). For \(y\notin\mathbb Z\) the centered fractional-part function has Fourier expansion
\(\{y\}-\tfrac12=-\sum_{\ell\ne0}e^{2\pi i\ell y}/(2\pi i\ell)\).
The variable \(G\) has \(\mathbb E G=\gamma/\log 2\) and characteristic function in this normalization
\(\mathbb E e^{2\pi i\ell G}=\Gamma(1-2\pi i\ell/\log 2)\), by integrating the exponential density. One may first use Fejér sums and then use exponential decay of these Gamma values to pass to the absolutely convergent averaged series. Hence
\[
 \mathbb E X_N-\log_2 N=
 \frac{\gamma}{\log 2}-\frac12+
 \sum_{\ell\ne0}
 \frac{\Gamma(1-2\pi i\ell/\log 2)}{2\pi i\ell}\,
             e^{2\pi i\ell\theta}.
\]
The first harmonic has amplitude \(1.5731577\ldots\times10^{-6}\); the whole oscillation has absolute value below \(2\times10^{-6}\). Indeed \(|\Gamma(1+iy)|^2=\pi y/\sinh(\pi y)\) by the reflection formula, so the higher-harmonic tail is bounded by a geometric series with ratio \(e^{-\pi^2/\log 2}\). Near \(\theta=0\) the mean correction is approximately \(0.3327473824\), and near \(\theta=1/2\) approximately \(0.3327449721\). The lattice phase exists exactly, despite the offset being nearly constant.

## 3. One analytic formula for the centered moments

For complex \(z\) with \(\Re z<\log 2\), the proxy's centered moment generating function is
\[
 \mathbb E\!\left[e^{z(X_N-\log_2N)}\right]
  =\sum_{\ell\in\mathbb Z}
    \frac{1-e^{-z}}{z+2\pi i\ell}\,
    \Gamma\!\left(1-\frac{z+2\pi i\ell}{\log 2}\right)e^{2\pi i\ell\theta}.
\]
Use the removable values at the apparent zeros of the denominator. Indeed the first fraction is the Fourier coefficient of \(u\mapsto e^{-z\{u\}}\), and \(X_N-\log_2N=G-\{\theta+G\}\). Fejér sums and the integrable envelope from \(\Re z<\log2\) justify averaging against \(e^{zG}\); the resulting sum is locally uniformly convergent by the vertical-strip Gamma bound. Differentiating at zero recovers all centered moments and the mean series above.

The same formula differs from the actual centered moment generating function by \(O(1/\log N)\) uniformly on compact subsets of this half-plane: apply the threshold error sums to exponential finite differences instead of polynomial weights. The only new positive-tail factor is \(e^{(\Re z)j}\); the proxy error's \(2^{-j}\) tail remains summable uniformly below \(\log2\). The half-plane is genuine, since any single site's lifetime already has geometric tail \(2^{-k}\).

**Dictionary scope.** The original object is the extreme of the overlapping lifetime process on one fair IID tape. The proxy is one discretized continuous Gumbel, not \(N\) independent primal trajectories. Its law controls expectations and centered moments here because the void error is summable over thresholds. The [native Collatz long-clock packet](collatz_native_root_literal_clock_exact_head_tail_20261211.md) instead produces a Pareto overshoot from source mixing; one cannot replace that clock with this maximum. Neither argument applies to the unedited single-1 Rule 30 seed.

## Numerical check of the exact proxy

The sums below evaluate the exact proxy, not a regression on simulated lifetime maxima. The \(k>80\) contributions are bounded by a polynomial times \(2^{-80}\), and the omitted left tail is much smaller.

```js

const gamma=0.57721566490153286061;
const F=(j,theta)=>Math.exp(-(2**(theta-j)));
const step=(theta,k)=>F(k+1,theta)-F(k,theta);
function stats(theta){
 let mean=0,second=0,tot=0;
 for(let k=-20;k<=80;k++){
  const z=step(theta,k);
  tot+=z;mean+=z*(k-theta);second+=z*(k-theta)**2;
 }
 if(Math.abs(tot-1)>1e-14)throw Error("mass");
 return {theta,correction:mean,oscillation:mean-(gamma/Math.log(2)-.5),variance:second-mean*mean};
}
const first=Math.sqrt(Math.PI*(2*Math.PI/Math.log(2))/Math.sinh(Math.PI*(2*Math.PI/Math.log(2))))/Math.PI;
if(!(first>1e-6&&first<2e-6))throw Error("harmonic");
for(const theta of [0,.125,.25,.5,.75,.875])console.log(stats(theta));
console.log({firstHarmonicAmplitude:first});
```
