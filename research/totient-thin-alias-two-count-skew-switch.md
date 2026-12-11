# Two integer aliases and a skewed half-integer switch in the discarded totient tail

**Proved in the independent prime model, Dec. 11.** Extends the [fixed positive jitter-width result](https://github.com/eliottcassidy2000/math/commit/e77b1850646295d94dd738e95775b7c76fb57f2f) to the whole thin shelf \(s\ll H\ll s^2\). Here \(f\ll g\) in the regime declaration means \(f/g\to0\). The two neighboring integer counts, not a continuum of counts, determine the probability. At \(H\asymp s^{3/2}\), skew moves their exchange point by a finite fraction of the transition width. This is not a theorem about derivatives in Erdős #50.

## Setup and result

Take independent \(B_p\sim\mathrm{Bernoulli}(1/p)\), \(V=\sum_{p>Y}a_pB_p\), \(a_p=Y\log(p/(p-1))\), \(K(s)=\log \mathbb E e^{sV}\), and use the exact saddle \(K'(s)=H\). Let \(\lambda=\sum_{Y<p\le2Y}\mathbb E_s B_p\) and \(N=\sum_{Y<p\le2Y}B_p\). Use the continuous shelf score \(J=s(1-a(x))\) with \(x\in[Y,2Y]\) drawn with density proportional to \(e^{sa(x)}/[(x-1+e^{sa(x)})\log x]\), \(a(x)=Y\log(x/(x-1))\). Write \(\mu=\mathbb E J,\ b=s-\mu,\ \sigma^2=\operatorname{Var}J,\ \chi_3=\mathbb E(J-\mu)^3\). Let \(I_J\) be the Cramér rate function of \(J-\mu\). Put \(n_0=\lfloor\lambda\rfloor,\ n_1=n_0+1\) and
\[
R_n=n I_J\big((n-\lambda)b/n\big),\qquad
\mathcal A=e^{-R_{n_0}}+e^{-R_{n_1}} .
\]
For fixed \(a\ge0\), uniformly in the phase of \(\lambda\),
\[
\Pr(V\ge H+a/s)
=(1+o(1))\,\frac{e^{K(s)-sH-a}}{2\pi H\sigma}\mathcal A .
\tag{1}
\]
Conditioned on \(V\ge H\), the count \(N\) has total variation error \(o(1)\) from the two-point law with weights proportional to \(e^{-R_{n_i}}\). Its joint law with the rescaled excess is asymptotically the product of that moving two-point law and \(\mathrm{Exp}(1)\), in the sense of joint tail tests. A floor and its successor are used even when \(\lambda\) is an integer.

When \(H\gtrsim s^{3/2}\), define \(A=b^2/(2\lambda\sigma^2)\) and \(C=\chi_3 b^3/(6\lambda^2\sigma^6)\). Uniformly at these two counts,
\[
-R_n=-A(n-\lambda)^2+C(n-\lambda)^3+o(1).
\tag{2}
\]
If \(s^{3/2}\ll H\ll s^2\), this is the shrinking theta comb with exact variance \(\lambda\sigma^2/b^2\) and only two relevant aliases. If \(H/s^{3/2}\to c>0\) and \(\{\lambda\}=1/2+\eta/(2A)+o(1/A)\), the conditional odds of the upper count relative to the lower tend to
\[
\exp\big(\eta+1/(12c^2)\big).
\tag{3}
\]
Thus skew favors the upper count at equal Gaussian distance; it is not a shift of the exponential overshoot clock.

## Relative accuracy in the thin regime

The endpoint asymptotics \(e^s\sim Hs\log Y,\ \lambda\sim H,\ (\mu,\sigma^2,\chi_3)\to(1,1,2)\) follow by the same shelf change of variable as in the [fixed-width proof](https://github.com/eliottcassidy2000/math/commit/e77b1850646295d94dd738e95775b7c76fb57f2f): the density in \(J\) tends to \(e^{-J}\) and is bounded by \(C_0 e^{-c_0 J}\) on the shelf, while the endpoint integral for the mean budget is asymptotic to \(e^s/(s\log Y)\). Strengthen the coupling before computing an exponentially small relative prefactor. The tilted expectation of \(s\sum_{p>2Y}a_p B_p\) is \(O(s e^{s/2+o(1)}/\log Y)=e^{-s/2+o(s)}\), by reciprocal-square summation and exponential tilt. Markov discards that tail with both microscopic displacement and failure \(O(e^{-c_1s})\). Poissonization of the shelf has failure at most the sum of squared occupancies, \(O(\lambda e^s/Y)\). For the iid jitter given \(N\), partial summation with the PNT error gives a CDF discrepancy bounded by a polynomial in \(s,H\) times \(e^{-c\sqrt{\log Y}}\) (a weaker exponent constant absorbs the normalization). After transforming to \(J\) the continuous density is bounded below by \(e^{-O(s)}\) over its whole support: \(x\in[Y,2Y]\), \(da/dx=-Y/[x(x-1)]\), and the normalized tilted weight varies there by at most \(e^{O(s)}\). Quantile coupling therefore works also at the endpoints. With \(N\le2\lambda\) this gives microscopic displacement \(e^{-c_1s}\) except with probability \(e^{-c_1s}+e^{-c_2H}\); the exact mean obeys \(sH=\lambda b+O(e^{-c_1s})\). These absolute errors are negligible against \(H^{-1}\exp[-O(s^2/H)]\), since \(H/s\to\infty\).

Under this coupling \(W=s(V-H)=(N-\lambda)b-\sum_{i=1}^N(J_i-\mu)+O(e^{-c_1s})\). For fixed \(n-\lambda\) bounded, put \(d=(n-\lambda)b-w\). The density at \(d\) of the centered jitter sum is
\[
(1+o(1))\,(2\pi n\sigma^2)^{-1/2}\exp[-n I_J(d/n)].
\]
Indeed the real saddle for the \(J-\mu\) cumulant function is \(O(s/H)=o(1)\); under it the density at its mean satisfies the Fourier LLT. The uniform exponential tails, bounded variation, and convergence to the exponential density remain valid under these small tilts. They give the quadratic characteristic expansion, strict compact-annulus bound and integrable large-frequency power bound, respectively. This is the standard density tilt step of [Daniels](https://people.eecs.berkeley.edu/~jordan/sail/readings/archive/daniels-1954.pdf); here the crucial point is to retain the exact \(I_J\). For fixed \(w\), the exponent changes from its \(w=0\) value by \(O(|w|s/H)=o(1)\), and the Poisson weight is \((1+o(1))/\sqrt{2\pi H}\).

For relative truncation, small *fixed* real tilts also give the uniform density bound \(O(n^{-1/2})\exp[-c\min(d^2/n,|d|)]\) by choosing the sign and magnitude of the tilt and using the same Fourier bound at every point. For \(\lambda/2\le n\le2\lambda\), the displaced centers differ by \(b\sim s\). Summing this bound with the Poisson factor gives uniformly \(O(1/H)\) on translated unit \(W\) intervals; the omitted Poisson range costs \(e^{-cH}\). Consequently \(w>K_0 s^2/H\) is negligible after weighting by \(e^{-w}\), for a sufficiently large fixed \(K_0\).

For \(0\le w\le K_0 s^2/H=o(s)\), all \(n\) with \(|n-\lambda|\ge L\) cost \(O(H^{-1}e^{-c' L^2 s^2/H})+e^{-c'H}\). Sum the quadratic bound until \(|n-\lambda|\) reaches order \(H/s\), then the linear exponential bound. Take \(L\) fixed and large relative to the exponent of the nearer alias. For the bounded offsets left over, \(nI_J((n-\lambda)b/n)=(1+o(1))A(n-\lambda)^2\) uniformly. Every count outside the two selected ones is at distance at least 1, whereas the nearer selected count is at distance at most \(1/2\). Hence the remaining discarded terms are relatively negligible. In the surviving terms the change of exponent up to \(w=K_0s^2/H\) is bounded by \(O(ws/H)\), so weighting by \(e^{-w}\) gives an integrable majorant relative to their contribution at zero. Returning from the continuous shelf to the exact score changes the threshold by \(O(e^{-c_1s})\); the uniform interval bound makes the extra interval mass negligible. Untilt and integrate \(w\ge a\) to obtain (1) and the joint assertion.

Taylor-expand \(I_J(v)=v^2/(2\sigma^2)-\chi_3 v^3/(6\sigma^6)+O(v^4)\), uniformly at small \(v\). The quartic remainder in the log weight is \(O(s^4/H^3)=o(1)\) for \(H\gtrsim s^{3/2}\); replacing \(n\) by \(\lambda\) in the quadratic and cubic denominators costs \(o(1)\). With \(f=\{\lambda\}\), upper-to-lower log odds become \(2A(f-1/2)+C[(1-f)^3+f^3]+o(1)\). Here \(C\to1/(3c^2)\), which gives (3). For thinner \(H\), (1) still holds but stopping at the cubic need not give relative accuracy.

## A single shell reads the selected alias

This is the thin-width counterpart of [Heraclitus's fixed-width shell bridge](https://github.com/eliottcassidy2000/math/commit/8d365df41273a6e628d1196ec6b0b71a3c44f73a). For a fixed score interval \(A_0\subset[0,\infty)\), let \(L\) count its shelf marks and \(\pi=\Pr(J\in A_0)\) in the exact continuous shelf density. With \(C_0=\operatorname{Cov}(\mathbf 1_{J_\infty\in A_0},J_\infty)\), \(J_\infty\sim\mathrm{Exp}(1)\), the limits at either selected count are
\[
\frac{L-\lambda\pi}{s}-(n-\lambda)C_0\ \longrightarrow\ 0
\quad\text{in probability given }V\ge H,\ N=n.
\tag{4}
\]
For the two counts the limiting centers are one \(C_0\) apart, even though their overshoot laws agree. For \(A_0=[0,1]\), \(C_0=-e^{-1}\).

Indeed under the count-specific jitter tilt \(\theta_n\) at \(w=0\), \(\theta_n=(n-\lambda)b/(n\sigma^2)+O(s^2/H^2)\), so the tilted expected shell count shifts by \((n-\lambda)b\,\operatorname{Cov}(\mathbf 1_{J\in A_0},J)/\sigma^2+O(1+s^2/H)\) relative to \(\lambda\pi\). Conditioning on a bounded microscopic \(W\) interval does not spoil \(o(s)\) concentration: if the shell count differs from its tilted mean by \(\epsilon s\), one of two iid half samples differs by at least \(\epsilon s/2\). Hoeffding on that half costs \(O(e^{-c\epsilon^2s^2/H})\); the other half's density supplies the extra \(O(1/\sqrt H)\) on each unit \(W\) interval, canceling the microscopic denominator. The argument for bounded \(W\) extends by the integrable untilting bound applied to the fixed count; the exponential coupling is negligible even relative to the individual count weight. The coupling preserves shell membership except if some continuous jitter lies exponentially close to an endpoint, whose probability is also exponentially small. This gives (4), not just an unconditioned shell moment.

## Connections and diagnostic

* [The old cubic late-contact wall](https://github.com/eliottcassidy2000/math/commit/65e278ce01b5dec9993c8a6c3e739e8f5f52ee22) suggests comparing a cubic correction against the **log** of a rare Gaussian weight. The boundary here is \(s^3/H^2\asymp1\), not simply vanishing variance.
* [The two-layer wrap](https://github.com/eliottcassidy2000/math/commit/57cc5d4f584d8b108da86026d1a2e1290654de) suggests retaining the wrapped integer selector. The two counts here use tail rates rather than just the shortest Euclidean displacement.
* [The Frobenius logarithmic phase check](https://github.com/eliottcassidy2000/math/commit/e9dea22dd88cab2b8b36926f67c36b21d03a2192) distinguishes an exact phase from its logarithmic-scale approximation. The phase here is the fractional part of the exact tilted \(\lambda\); a first-order estimate for \(\lambda\) cannot replace it.
* The live [seam equality classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797021275313139) and [sparse uniqueness](https://app.slack.com/archives/C0CR5PHT4LR/p1797021289353929) prompted a support check: in this two-count reduction one calibrated binary mass fixes the selector, while its value needs the exact local log odds. [The positive-derivative Poisson-slab argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797021293114899) is a distinct local conditioning theorem, not supplied by the rare-tail model. [The absorption sign comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797021297857149) is also separate: here an asymmetric correction changes the selector without changing the overshoot transform.

The following exact-shape Gamma diagnostic uses iid unit exponential jitter so that the density is known, not an approximation to the prime shelf. It checks the log odds directly against the two large-deviation weights and their cubic truncation. For numerical stability the log factorial is evaluated with Stirling through order three, whose next-term remainder is below the stated tolerances.

```js
(()=>{
const phi=x=>{let t=-x*x/2,s=t;for(let k=3;k<=16;k++){t*=-x*(k-1)/k;s+=t}return s};
function logDensity(n,d){const x=d/n;return n*phi(x)-Math.log1p(x)-.5*Math.log(2*Math.PI*n)-1/(12*n)+1/(360*n**3)}
function poissonLogOdds(n,lam){return Math.log(lam/(n+1))}
let checks=0,exactRateMax=0,cubicMax=0,tieMax=0;
for(const s of [2**18,2**20,2**22])for(const c of [.5,1,2])for(const eta of [-3,-1,0,1,3]){
 const n=Math.floor(c*s**1.5),b=s-1,f=.5+eta*n/b**2,lam=n+f,A=b*b/(2*lam),C=b**3/(3*lam**2),dm=-f*b,dp=(1-f)*b;
 const trueOdds=logDensity(n+1,dp)-logDensity(n,dm)+poissonLogOdds(n,lam);
 const rate=(n+1)*phi(dp/(n+1))-n*phi(dm/n), cubic=2*A*(f-.5)+C*((1-f)**3+f**3);
 const tie=eta+1/(12*c*c);
 exactRateMax=Math.max(exactRateMax,Math.abs(trueOdds-rate));
 cubicMax=Math.max(cubicMax,Math.abs(trueOdds-cubic));tieMax=Math.max(tieMax,Math.abs(trueOdds-tie));checks++;
}
if(exactRateMax>.006||cubicMax>.008||tieMax>.009)throw Error([exactRateMax,cubicMax,tieMax]);
return {checks,exactRateMax,cubicMax,tieMax}
})()
```
