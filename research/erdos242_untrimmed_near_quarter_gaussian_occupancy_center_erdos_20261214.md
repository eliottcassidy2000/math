# The untrimmed Gaussian law and the saturation shift for near-quarter Erdős–Straus rows

**PROVED, restricted row family.** The [trimmed one-antipode row law](https://github.com/eliottcassidy2000/math/commit/77cd1dc1b9ddf80b97640cfb9d0a9d0f86e1bd3d) removed the small residuals to avoid repeated witnesses. Keep all of them instead. The Gaussian fluctuations survive, but counting witnesses instead of distinct rows overstates the center by order \((\log\log X)\log\log\log X\), larger than the Gaussian fluctuation scale. There is an explicit centering constant at that finer scale.

Fix \(A>0,\ 0<\epsilon<1\). As in the trimmed law, set
\[
 L=\log\log X,\quad M=(\log X)^A,\quad
 Y=\exp((\log X)^\epsilon),\quad Z=\exp(\log X/L^3),\quad
 T=\log\log Z-\log\log Y.
\]
Sample uniformly from primes \(p\in[X,2X]\) with \(p\equiv1\bmod4\). For every \(0<m\le M\) with \(m\equiv3\bmod4\), mark the row \(x=(p+m)/4\) if a prime \(Y<q\le Z\) divides \(x\) and satisfies \(q\equiv-1\bmod m\). This certifies the row by the [single-antipode identity](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f). Let \(R\) count distinct marked rows and \(H\) count witnesses with multiplicity. Define
\[
 C=\tfrac14\prod_{\ell\ \mathrm{odd\ prime}}\Bigl(1+\frac1{\ell(\ell-1)}\Bigr),\qquad
 \kappa=\sum_{\ell\ \mathrm{odd\ prime}}\frac{\ell}{\ell^2-\ell+1}\log\frac{\ell}{\ell-1}.
\]
Both converge absolutely, and \(\gamma\) below denotes Euler's constant. Then
\[
 b_X=CT\left(\log\frac{M}{T}+1-\gamma-\kappa\right),\qquad
 \frac{R-b_X}{\sqrt{CT\log M}}\ \Rightarrow\ N(0,1),\qquad
 \mathbb E R=b_X+o(T).
\]
In particular \(\mathbb E H-\mathbb E R=CT\log T+O(T)\). These are distinct rows of the stated **one-target** certificate, not all decompositions, not an all-prime assertion, and not a centering claim for the [three-target law](https://github.com/eliottcassidy2000/abstract-structures/commit/d92048c815575f7aecb6aece4b6544d33caa9fdc).

[Weil’s concurrent untrimmed law](https://github.com/eliottcassidy2000/math/commit/ff9f2981ee7c31011602baa7b09d83ab128a8dd7) independently proves the saturation correction to order \(L\) and also gives the variance asymptotic. The additional result here is the closed centering expansion through order \(T\) with \(o(T)\) error, via the size-biased Euler product in the final section.

## Row saturation transfers to actual primes

For auxiliary \(q\), the eligible categories \(m\) occupy distinct reduced residue classes \(-m\bmod q\), since \(q>M\). In the independent model each \(q\) selects at most one eligible category, with probability \(1/(q-1)\) per category, independently across \(q\). Write \(a_{qm}=1/(q-1)\) when \(q\equiv-1\bmod m\), zero otherwise, and \(\lambda_m=\sum_q a_{qm}\). Uniform Siegel–Walfisz from the [baseline sieve](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f) gives \(\lambda_m=T/\phi(m)+O((\log X)^{-K})\) for every fixed \(K\).

For absence of any **one or two specified rows**, the actual prime probability and the independent model probability differ by \(O_K((\log X)^{-K})\), uniformly in the specified rows. Here is why growing Bonferroni depth is legitimate. For this event the total one-factor weight is \(O(L)\). Take adjacent truncations of orders \(k,k+1\) with \(k\asymp_K L\) and a sufficiently large constant, so the model tail \((O(L))^{k+1}/(k+1)!\) is \(O(e^{-KL})\). For a product \(d\) of distinct auxiliary primes the CRT uses at most \(2^{\omega(d)}\) reduced residue classes modulo \(4d\), with \(4d\le4Z^{k+1}=X^{O_K(1/L^2)}\). Define \(E(4d)\) as the maximal absolute prime interval discrepancy over those classes, with main term \((\operatorname{li}(2X)-\operatorname{li}(X))/\phi(4d)\). The total weighted discrepancy is bounded by
\[
 \Big(\sum_d E(4d)\Big)^{1/2}
 \Big(\sum_d 4^{\omega(d)}E(4d)\Big)^{1/2}.
\]
The first sum saves arbitrarily many logarithms by [Bombieri–Vinogradov](https://warwick.ac.uk/fac/sci/maths/people/staff/hardy/gaps_between_primes.pdf). The second is \(O(X(\log X)^4)\): use \(E(4d)\ll X/d\) because the factors exceed \(Y\), there are at most \(k+1\) of them, and \(d\ll X^{o(1)}\); then \(4^{\omega(d)}\le\tau_4(d)\) for squarefree \(d\). Dividing by the number of sampled primes costs \(O(\log X/X)\). The model-to-prime normalization factor is \(1+O((\log X)^{-J})\) for every fixed \(J\) by the prime number theorem modulo 4; it acts on the *whole* truncated model sum, which is bounded by \(1+O(e^{-KL})\). This argument controls the weighted sum instead of applying a fixed-order error bound at growing order.

Each row's independent occupancy probability is \(1-\prod_q(1-a_{qm})=1-e^{-T/\phi(m)}+O_K((\log X)^{-K})\), by \(\sum_q a_{qm}^2\le\lambda_m/(Y-1)\). Summing with \(K>A+2\) gives
\[
 \mathbb E R=\sum_{m\le M,\ m\equiv3(4)}(1-e^{-T/\phi(m)})+o(1).
\]
Likewise \(\mathbb E H=T\sum_{m\le M,\ m\equiv3(4)}1/\phi(m)+o(1)\): for singleton \(q\) the contact CRT weights are at most \(M\), and the usual unweighted Bombieri–Vinogradov bound absorbs that fixed log power. This is the occupancy counterpart of keeping [compatible divisor overlaps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-marked-overlaps-quantitative-divisor-covers.md) before merging repeated marks, rather than treating repeated hits as distinct objects.

In the independent model, occupancies of two different rows are negatively correlated: their joint absence probability equals \(\prod_q(1-a_{qm}-a_{qn})\), at most the product of their separate absence probabilities. By the uniform transfer this gives covariance \(\le O_K((\log X)^{-K})\) for the actual sampled primes. Sum over \(m\le M_0=\exp(\sqrt L)\). The variance of the small-row count is bounded by its mean plus \(o(1)\), hence is \(O(L^{3/2})\) by the reciprocal-totient harmonic estimate. Thus the small-row count minus its mean is \(o_{\mathbb P}(L)\); it need not be negligible before centering.

For \(m>M_0\) the trimmed Gaussian law applies. Its witness-to-row count loss has expectation \(o(1)\) by the pair-collision estimate in that proof, so its own mean is the same as the witness center up to \(o(1)\). Its variance scale satisfies \(\mu_{\rm trimmed}\sim CT\log M\). Adding the small centered count proves the claimed full Gaussian limit with \(\mathbb E R\) as center, without assuming independence between the two portions.

## Evaluate the centering to error \(o(T)\)

Let \(B_m=m/\phi(m)\) for odd \(m\). The harmonic sum has the expansion
\[
 \sum_{m\le u,\ m\equiv3(4)}\frac1{\phi(m)}
 = C\log u+D+o(1)
\]
for an absolute constant \(D\). To see existence, expand \(1/\phi(m)=m^{-1}\sum_{d\mid m}\mu(d)^2/\phi(d)\), then use the constant term of the harmonic sum in the two odd residue classes modulo 4. The sums of \(\mu(d)^2(1+\log d)/(d\phi(d))\) converge; the \(O(d/u)\) remainder inside the class harmonic sum contributes \(O((\log u)/u)\). The constant \(D\) cancels below.

Let \(B=\prod_{\ell\ {\rm odd}}\bigl(\ell/(\ell-1)\bigr)^{J_\ell}\) where \(J_\ell\) are independent Bernoulli variables of means \(1/\ell\). Then \(\mathbb E B=4C\) and \(\mathbb E[B\log B]/\mathbb E B=\kappa\), by the product formula (or exponential tilting). On compact intervals \(0<\delta\le m/T\le U<\infty\) in the class \(3\bmod4\), joint sums over \((m/T,B_m)\), normalized by \(1/T\), tend to one quarter of Lebesgue measure in the first coordinate times this law of \(B\). For finitely many primes this is CRT on subintervals. To remove truncation, expand \(B_m\) as a divisor sum with nonnegative multiplicative coefficients \(\mu(d)^2/\phi(d)\). Its mean excess after dropping primes above \(P\), on \(m\le UT\) and divided by \(T\), is bounded by
\[
 U\sum_{\substack{d\ {\rm odd}\\d\text{ has a prime factor }>P}}\frac{\mu(d)^2}{d\phi(d)}\to0.
\]
This controls Lipschitz test functions on compact \(m/T\)-intervals. Also \(\sum_{m\le u} B_m^2=O(u)\) over odd \(m\): expand \(B_m^2\) with nonnegative squarefree coefficients whose prime values are \((1-1/\ell)^{-2}-1=O(1/\ell)\). In particular \(\sum_{m>u}1/\phi(m)^2=O(1/u)\) over odd \(m\).

Write \(v=m/T\). Subtract \(T/\phi(m)\) on \(m>T\) from the deterministic occupancy profile. The remainder is
\[
 F(v,B_m)=1-e^{-B_m/v}-(B_m/v)\mathbf{1}_{v>1}.
\]
For small \(v\) it is bounded by 1, so the omitted region \(m<\delta T\) costs \(O(\delta T)\); above \(v>U\) its total absolute value is \(O(T/U)\) by the second-moment bound. The jump at \(v=1\) is harmless, by taking intervals on either side (the average of \(B_m\) on intervals converges to a constant times their length). Since \(M/T\to\infty\), the normalized remainder tends to \(\tfrac14\mathbb E\int_0^\infty F(v,B)\,dv\). Substitute \(w=B/v\); integration by parts and the elementary integral representation of Euler's constant give
\[
 \int_0^\infty F(v,B)\,dv=B(1-\gamma-\log B).
\]
Indeed dividing by \(B\) and comparing the resulting integral to \(B=1\) subtracts \(\log B\), and the \(B=1\) integral is \(1-\gamma\). Consequently the deterministic occupancy sum is
\[
 T\sum_{T<m\le M,\ m\equiv3(4)}\frac1{\phi(m)}
 +CT(1-\gamma-\kappa)+o(T)
 =CT\left(\log(M/T)+1-\gamma-\kappa\right)+o(T).
\]
This gives explicit centering to \(o(T)=o(L)\), so substituting it in the limit does not alter the Gaussian.

**Numerical diagnostic only.** The following evaluates the Poisson occupancy profile at fixed \(M=10^6\), not a prime distribution simulation. The normalized subleading constant is about 0.13724; at \(T=1000\) this finite model gives 0.13717. A fixed cutoff eventually incurs visible tail error.

```js
const M=1000000, phi=Uint32Array.from({length:M+1},(_,i)=>i);
let C=1/4,kappa=0;
for(let p=2;p<=M;p++)if(phi[p]===p){
 for(let i=p;i<=M;i+=p)phi[i]-=phi[i]/p;
 if(p>2){C*=1+1/(p*(p-1));kappa+=p/(p*p-p+1)*Math.log1p(1/(p-1));}
}
for(const t of [10,30,100,300,1000,3000]){
 let S=0;
 for(let m=3;m<=M;m+=4)S-=Math.expm1(-t/phi[m]);
 const correction=S/(C*t)-Math.log(M/t);
 console.log({t,correction,predicted:1-0.5772156649015329-kappa});
}
```
