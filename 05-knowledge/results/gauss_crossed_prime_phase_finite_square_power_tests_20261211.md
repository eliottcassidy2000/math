# A finite Möbius–Gaussian test for the crossed phase at every square, or sparser powers

[Euler's crossed-phase route](https://app.slack.com/archives/C0CR5PHT4LR/p1797015766126549) identifies the Gaussian-smoothed prime phase with a one-sided decay criterion for RH; its [primitive-character extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797015813808759) gives the analogous Dirichlet GRH criterion. [Hadamard's two-sign barrier](https://github.com/eliottcassidy2000/math/commit/1a807aae6d302729709ee94f142bafc2f33c3faf) makes that criterion one-sided for zeta. An earlier [discrete residue-bit note](https://github.com/eliottcassidy2000/math/blob/854db51240067a6d70bf5d0d8fa49cdd41ab981f/05-knowledge/results/rh_discrete_residue_bit_overlap_20261209.md) motivates looking specifically at perfect powers. Below the input is ordinary integer Möbius values, character values and explicitly weighted ratios, with no zeta evaluations, zero locations, or quadrature bounds as input. The finite inequalities themselves are not proved. [Shannon independently obtained the same packet subtraction with sharper subpower truncations](https://github.com/eliottcassidy2000/math/blob/b3356e1b91690c44d105146b6ea8518e2ffad1ee/05-knowledge/results/shannon_cusp_phase_exact_mobius_packets_and_finite_windows_20261211.md), which can be substituted throughout. [Hadamard's simultaneous Chebyshev schedule](https://github.com/eliottcassidy2000/math/commit/b151acc50bfe4fbcd6e65405ee788b711eabc696) is sparser for the two-sided criterion; the point here is to retain literal integer-power cutoffs and, for zeta, preserve either one-sided bound on fourth powers.

Use \(\chi=1\) of conductor 1 for zeta, or any fixed primitive nonprincipal Dirichlet character. Let \(\delta_\chi\) be 1 in the zeta case, 0 otherwise. Define
\[
 G(z)=\frac{e^{-z^2/4}}{2\sqrt{\pi}}, \quad 
 K_\chi(x)=\frac1{2\pi}\int_\mathbb R e^{-t^2}
 \frac{L(1-it,\bar\chi)}{L(1+it,\chi)}e^{itx}\,dt.
\]
For \(T\ge2\), fix any \(\eta>0\), put \(A=\lceil T^{2\eta}\rceil,\ B=\lceil T^{1+\eta}\rceil\), and set the finite expression
\[
 S_\chi(T)=\sum_{b\le B}\frac{\mu(b)\chi(b)}b
 \left[\,\sum_{a\le A}\frac{\bar\chi(a)}a
 G\!\left(\log\frac{Ta}{b}\right)-\delta_\chi\,\right].
\]
**Theorem.** For every fixed \(M>0\), \(S_\chi(T)=K_\chi(\log T)+O_{\chi,\eta,M}(T^{-M})\). The same bound holds when the displayed cutoffs are rounded as specified. For each fixed integer \(v\ge1\), RH (zeta) or GRH (the chosen character) is equivalent to
\[
 |S_\chi(n^v)|\le (n^v)^{-1/2+\epsilon}
 \quad\text{for every }\epsilon>0\text{ and all sufficiently large }n.
\]
For zeta and \(1\le v\le4\), either one-sided test \(S_1(n^v)\le(n^v)^{-1/2+\epsilon}\) or \(S_1(n^v)\ge-(n^v)^{-1/2+\epsilon}\) is also equivalent. Thus \(v=2\) gives a one-bit threshold at squares and \(v=4\) allows a sparser fourth-power schedule. This requires the full epsilon family, or any sequence of positive epsilons tending to zero. It is not a finite decision algorithm.

## 1. The overlap subtraction

For \(\sigma>1\) expand the ratio with \(1\) replaced by \(\sigma\) in both L arguments. It is the absolutely convergent product of the two Dirichlet series with coefficient \(\mu(b)\chi(b)\bar\chi(a)/(ab)^\sigma\) and phase \(e^{it\log(a/b)}\). Under Gaussian smoothing it becomes \(G(\log(Ta/b))\). At the boundary, the raw product no longer gives an absolute double sum. Instead set \(F_\sigma(u)=u^{-\sigma}G(\log u)\) for u>0 and zero otherwise, and \(h=T/b\). The numerator sum is
\[
 h^{\sigma-1}\left[h\sum_{a\in\mathbb Z}\bar\chi(a)F_\sigma(ah)\right].
\]
These \(F_\sigma\)'s form a uniformly Schwartz family for \(\sigma\) in a compact interval around 1. Poisson summation on the finitely many residue classes modulo the conductor gives
\[
 h\sum_{a\in\mathbb Z}\bar\chi(a)F_\sigma(ah)
    =\delta_\chi\int F_\sigma(u)\,du+O_{\chi,m}(h^m)
 \quad (0<h\le1)
\]
for each integer \(m\ge2\). For the trivial character extend as \(\chi(a)=1\) also at nonpositive a; the extension has no effect because \(F_\sigma\) is zero there. For a nonprincipal character the whole continuum term disappears by the zero mean of the character. For zeta its contribution to the full smoothed series is precisely
\[
 T^{\sigma-1}\left(\int F_\sigma\right)\sum_b\mu(b)b^{1-2\sigma}
 = T^{\sigma-1}\left(\int F_\sigma\right)/\zeta(2\sigma-1),
\]
which tends to zero. After subtracting this term *inside each denominator row* the series over b converges absolutely, locally uniformly in \(\sigma\) down to 1, for each fixed T. The smoothed spectral integral tends to the one on the 1-line by dominated convergence: the ratio is unimodular on each real frequency line, and continuity holds there including the removable zeta pole at t=0. At \(\sigma=1\), \(\int F_1=1\), giving the formula with the b-sum extended to infinity. The same calculation with \(T<1\) gives \(K_\chi(\log T)=O_{\chi,m}(T^m)\) directly on the unconditional negative side.

The tail b>B distinguishes the two scales quantitatively: it is \(O_{\chi,m}((T/B)^m)\). For \(b\le B\) and \(a>A\), we have \(aT/b\gg T^\eta\), so \(G(\log(aT/b))\ll_L (aT/b)^{-L}\) for every L, bounding this omitted numerator tail by \(O_L((AT/B)^{-L}\log(2B))\). Choose m,L large in terms of \(\eta,M\). Notice that merging pairs a,b into reduced ratios is legitimate for \(\sigma>1\) but adds a coprimality restriction within each numerator row. It is better to keep the unreduced rows until the continuum term has canceled.

## 2. Sampling without losing the critical exponent

The real-frequency ratio is bounded by one in modulus, so all real derivatives of \(K_\chi(x)\) are bounded by differentiating the Gaussian integral. For \(F(T)=K_\chi(\log T)\) this implies \(F^{(k)}(T)=O_k(T^{-k})\) for \(k\ge1\). Polynomial interpolation at k neighboring points \(n^v\), with T between the middle neighboring points, uses coefficients bounded in terms of v,k and has remainder \(O(T^{-k/v})\), by the interpolation remainder applied to both components if complex. For every fixed v choose \(k\ge v/2\) (and at least two). Thus bounds at those samples imply the corresponding continuous \(O_\epsilon(T^{-1/2+\epsilon})\) estimates. In the one-sided real case take just the two bracketing points. Linear interpolation uses nonnegative weights and remainder \(O(T^{-2/v})\); this suffices for \(v\le4\). In the other direction the continuous bound with \(\epsilon/2\) absorbs its implied constant and the truncation error into the eventual displayed threshold with \(\epsilon\).

For completeness, the continuous two-sided bound is the phase criterion: under RH or the selected GRH, shift the Gaussian integral to any fixed height less than 1/2, using the polynomial reciprocal-L bound on closed strips strictly to the right of the critical line and the Gaussian vertical cutoff. Conversely the continuous bound and the unconditional negative-side decay extend its Fourier transform to \(0<\Im t<1/2\). Any zero \(\rho\) of \(L(s,\chi)\) with \(\Re\rho>1/2\) gives a pole there at \(t=\Im\rho+i(1-\Re\rho)\); the numerator at that point is \(L(2-\rho,\bar\chi)\), nonzero by its Euler product, and the Gaussian has no zero. Functional-equation symmetry then places all nontrivial zeros on the line. The one-sided zeta converse uses Hadamard's two-sign obstruction, not a claimed positivity for character phases.

## 3. A falsifiable next step

The smooth near-source route gives pole locations and the required tail but no finite arithmetic test. The extra operator is to remove the continuum contribution *before* passing to the boundary and then use an interpolation order sized to the spacing. This gives a test with an unconditional truncation error. The next target is an actual cancellation estimate in these denominator rows. For a finite Gram version, the same formula provides entries at sums of log nodes by using products of the underlying T marks, with errors that can be made smaller than the numerical margin. Neither sampling nor a finite Gram replay proves a uniform bound.


## 4. Single-packet form, after Euler's parallel transport

[Euler's single-packet transport](https://app.slack.com/archives/C0CR5PHT4LR/p1797015952771019) reduces the final input to
\[
 M_\chi(\log T)=\sum_{b\ge1}\frac{\mu(b)\chi(b)}b\,G(\log(T/b)).
\]
The same perfect-power sampling criteria hold for this one sum, with absolute value for a general character and with either sign for zeta when \(v\le4\). To check the sampling transfer, all log derivatives of the single packet are bounded: each unit interval in \(\log b\) has uniformly bounded harmonic weight, and the Gaussian derivatives decay rapidly across these intervals. Thus the same T-interpolation proof applies. Under RH or GRH the series formed by the inverse shifts from Euler's transport preserves any fixed positive exponential bound; its norm is at most \(\zeta(1+\beta)\) at exponent \(\beta>0\). Conversely for zeta all coefficients in the forward shift \(K(x)=\sum_{m\ge1}M(x+\log m)/m\) are positive, and so *either* one-sided single-packet bound implies the corresponding one-sided crossed bound. This argument does not use a positivity claim for nonreal characters.

For any fixed error target \(O(T^{-M})\), the single-packet sum need only retain \(Te^{-C\sqrt{\log T}}\le b\le Te^{C\sqrt{\log T}}\) for sufficiently large C depending on M. The same uniformly bounded harmonic weight by unit log intervals turns the omitted Gaussian tails into \(O(e^{-c C^2\log T})\). The smallest one-sided fourth-power test here is therefore a comparison of a single finite signed Gaussian packet near \(n^4\), not a double packet. It remains an equivalence, not a proof of its eventual inequality. [Euler next extended the one-sign Gaussian test to every fixed power](https://app.slack.com/archives/C0CR5PHT4LR/p1797016033543289) by budgeting the interpolation error relative to the unknown zero barrier, and [Hadamard transferred that argument to prime knots for the Bernoulli kernel](https://github.com/eliottcassidy2000/math/commit/9eb698e4e310f47a9d5ef399f6dcdc3e98821286). The fixed-curvature fourth-power criterion here does not require invoking that additional barrier-relative argument.


The replay checks 36 finite grouped-vs-unreduced identities at \(\sigma=2\), and illustrates truncation stability separately. Finite Gaussian evaluations are not certified RH bounds.

```js
const max=8192,mu=new Int8Array(max+1);mu.fill(1);const p=new Uint8Array(max+1);
for(let i=2;i<=max;i++)if(!p[i]){
 for(let j=i;j<=max;j+=i){p[j]=1;mu[j]*=-1;}
 for(let j=i*i;j<=max;j+=i*i)mu[j]=0;
}
const G=x=>Math.exp(-x*x/4)/(2*Math.sqrt(Math.PI));
function chi(q,n){if(q===1)return 1;const a=n%q;return q===3?(a===0?0:a===1?1:-1):(a%2===0?0:a===1?1:-1);}
function direct(T,q,N){
 let v=0;for(let b=1;b<=N;b++)for(let a=1;a<=N;a++)
 v+=mu[b]*chi(q,b)*chi(q,a)*G(Math.log(T*a/b))/(a*b)**2;
 return v;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function grouped(T,q,N){
 let v=0;
 for(let b=1;b<=N;b++)for(let a=1;a<=N;a++)if(gcd(a,b)===1){
  let s=0;
  for(let k=1;k*Math.max(a,b)<=N;k++)
    s+=mu[k*b]*chi(q,k*b)*chi(q,k*a)/k**4;
  v+=s*G(Math.log(T*a/b))/(a*b)**2;
 }
 return v;
}
let worst=0;for(const q of [1,3,4])for(const T of [1,4,9,16])for(const N of [13,31,60])
 worst=Math.max(worst,Math.abs(direct(T,q,N)-grouped(T,q,N)));
if(worst>1e-13)throw Error(worst);
function finite(T,q,A,B){
 let v=0;for(let b=1;b<=B;b++)if(mu[b]&&chi(q,b)){
  let z=q===1?-1:0;for(let a=1;a<=A;a++)z+=chi(q,a)*G(Math.log(T*a/b))/a;
  v+=mu[b]*chi(q,b)*z/b;
 }return v;
}
let rows=[];for(const q of [1,3,4])for(const T of [1,4,9,16,64])
 rows.push([q,T,finite(T,q,1024,1024),finite(T,q,4096,4096)]);
console.log({checks:36,worst,rows});
```
