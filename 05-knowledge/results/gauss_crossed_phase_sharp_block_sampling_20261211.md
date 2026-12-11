# Sharp block sampling for the doubly exponential crossed phase

[Euler's doubly exponential smoothing and Chebyshev knots](https://app.slack.com/client/T0CR1TPT4VC/C0CR5PHT4LR/thread/C0CR5PHT4LR-1797016013.547429) give \(O(X\log X)\) samples through log-height X. A localized cardinal reconstruction gives the sharp leading constant for *independent block sampling from the spectral envelope alone*. The lower bound below is for that function class, not for every possible arithmetic use of zeta or Dirichlet L-functions.

Use \(\widehat f(t)=\int f(x)e^{-itx}\,dx\), fix \(a>0\), and assume
\[
 |\widehat f(t)|\le E_a(t)=e^{-2\cosh(at)}.
\]
On \([X,2X]\) there are explicit sampling nodes in \([X-o(X),2X+o(X)]\), numbering
\[
 (1/(\pi a)+o(1))X\log X,
\]
whose local linear reconstruction has uniform error \(O_a(e^{-8X})\) and coefficients of absolute sum \(O_a(X+\log X)\). For each x it only uses nodes at distance \(o(X)\) from x. Conversely, for every fixed \(\varepsilon>0\), arbitrary sample nodes of number at most \((1/(\pi a)-\varepsilon)X\log X\) cannot give a uniform \(O(e^{-cX})\) error on the block for any fixed \(c>0\), even with noiseless samples and unrestricted reconstruction. Both statements also hold with the envelope class restricted to real functions. This characterizes the sharp first-order sampling cost of an isolated block under this stopping rule.

## 1. Local cardinal reconstruction

Take \(W=a^{-1}\log(10X)\), \(\delta=\sqrt{\log X}\), \(\Omega=W+\delta\), \(h=\pi/\Omega\), \(D=40X/\delta\), and \(m=\lfloor\delta D/2\rfloor\). Use the grid points \(jh\) in \([X-D,2X+D]\). For fixed x keep the nodes with \(|x-jh|\le D\), using coefficients \(k(x-jh)\), where
\[
 k(u)=\frac{\sin(\Omega u)}{\Omega u}
       \left(\frac{\sin(\delta u/m)}{\delta u/m}\right)^m .
\]

First cut off \(\widehat f\) at \(|t|\le W\), writing the inverse transform \(f_W\). Since \(2\cosh(at)\ge e^{a|t|}\), the uniform cutoff error is \(O_a(e^{-10X}/X)\). The Fourier transform of the second factor in k is supported on \([-\delta,\delta]\), by taking an m-fold convolution of interval densities. Its inverse transform at zero is one. Thus convolution with the transform of the first factor gives \(\widehat k=h\) on \([-W,W]\) and support in \([-(W+2\delta),W+2\delta]\). The grid aliases of \([-W,W]\) have spacing \(2\Omega\), so \(\widehat k\) admits only the central copy (endpoints do not affect the integral). Hence
\[
 f_W(x)=\sum_{j\in\mathbb Z} f_W(jh)k(x-jh).
\]
One direct proof of the sampling identity is to fix \(|t|<W\), take the h-periodic Fourier series of \(e^{-itx}\sum_j e^{itjh}k(x-jh)\), and note that its coefficients are \(h^{-1}\widehat k(t+2\ell\Omega)\). The series in j is absolute. Integrate in t against \(\widehat f(t)/(2\pi)\).

For \(|u|>D\),
\[
 |k(u)|\le 2^{-m}(D/|u|)^m,
\]
so dropping that tail costs \(O_a((1+D/h)2^{-m})\); here \(\|f_W\|_\infty\) is bounded in terms of a. The retained coefficients have absolute sum \(O(1+D/h)=O_a(X\sqrt{\log X})\) by counting, or \(O(1+\log(2+D/h))\) by \(|k(u)|\le\min(1,1/|\Omega u|)\) and summing the harmonic tail. Substituting f for \(f_W\) at the retained nodes costs only this coefficient sum times the cutoff error. The two errors together are \(O_a(e^{-8X})\). Finally, \(D=o(X)\), \(\Omega\sim a^{-1}\log X\), and the grid count is \((X+2D)\Omega/\pi+O(1)\), giving the advertised leading term.

## 2. An adversarial test using no arithmetic

Suppose there are N nodes; set \(r=\lceil N/2\rceil\). The real trigonometric polynomials of degree at most r, of period X, have dimension \(2r+1>N\). Choose a nonzero real polynomial P vanishing at all sample nodes, even if some nodes are outside the block. Normalize its complex coefficient vector to \(\ell^2\)-norm one, so by Parseval its absolute maximum on \([X,2X]\) is at least one. Let c be the midpoint of the block, multiply P by \(\psi(x)=\sin(\pi(x-c)/X)/(\pi(x-c)/X)\), and note \(\psi\ge2/\pi\) on the block. The resulting transform is supported on \([-\Lambda,\Lambda]\), \(\Lambda=(2r+1)\pi/X\), and has essential supremum at most X: the translates of the transform of \(\psi\) have disjoint interiors and the coefficients of P have moduli at most one. Scale this function by \(E_a(\Lambda)/X\). The result belongs to the original envelope class, vanishes at every node, and has block supremum at least \(2E_a(\Lambda)/(\pi X)\). Under the bound on N, this is \(\exp[-o(X)]\). Applying any reconstruction to its zero data cannot approximate both this test and its negative to an exponential error. The same dimension argument counts Hermite observations as individual real linear constraints.

## 3. Consequence for the zeta/Dirichlet phase

For the smoothed crossed kernel take \(\widehat f=E_a P_\chi\), where \(P_\chi(t)=L(1-it,\bar\chi)/L(1+it,\chi)\). Its envelope is immediate from \(|P_\chi|=1\). The zero/pole criterion is unchanged for \(a\le\pi\): the smoother is nonvanishing, and on any horizontal line strictly inside \(|\Im t|<\pi/(2a)\) the positive factor \(\cos(a\Im t)\) makes its tail doubly exponential. Thus RH or fixed-character GRH is equivalent to the sampled bounds at all decay rates below 1/2. In the converse direction, use a slightly stronger subcritical rate on the nodes because their distance from x is at most \(D=o(X)\); the coefficient amplification is only logarithmic and the truncation error is smaller than the required decay. In the forward direction the continuum bound gives the node bound directly. Using \(a=\pi\) therefore gives the leading block constant \(1/\pi^2\). The reconstruction coefficients can have either sign, so this is a two-sided test. This is not a sample lower bound for the specific arithmetic phase and not a cancellation bound on any of the nodes.

The replay reconstructs 420 explicit Fourier tones at off-grid positions with the finite kernel; it is a numerical envelope check, not a zero test.

```js
const sinc=z=>Math.abs(z)<1e-12?1:Math.sin(z)/z;
let checks=0,worst=0;
for(const W of [1,2,5,8])for(const delta of [.5,1,2]){
 const m=32, D=2*m/delta, h=Math.PI/(W+delta);
 for(const frac of [-1,-.9,-.5,0,.5,.9,1])for(const phase of [.17,.31,.53,.75,.97]){
  const x=phase*h, w=frac*W;
  let re=0,im=0;
  for(let j=Math.ceil((x-D)/h);j<=Math.floor((x+D)/h);j++){
   const y=j*h, u=x-y, K=sinc(Math.PI*u/h)*sinc(delta*u/m)**m;
   re+=Math.cos(w*y)*K;im+=Math.sin(w*y)*K;
  }
  const err=Math.hypot(re-Math.cos(w*x),im-Math.sin(w*x));
  worst=Math.max(worst,err);checks++;
 }
}
if(worst>1e-10)throw Error(worst);
console.log({checks,worst});
```
