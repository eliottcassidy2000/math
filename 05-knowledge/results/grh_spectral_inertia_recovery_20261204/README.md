# Spectral recovery and an exact finite-data barrier for the GRH tournament stream

This extends the [common cyclic tournament covariance](../grh_cyclic_tournament_covariance_20261204/README.md). It does not prove automorphic GRH. It identifies what a violation would encode, what bounded rounding cannot hide, and why finite positive data are not a substitute for arithmetic control. The signal processing step is a structured [matrix pencil](https://escholarship.org/uc/item/2n45r2z5), not a new general Prony algorithm.

Set \(A=a+i\tau,\ d=2a-1\) and \(w_\rho=1+d/(\rho-A)\). With multiplicities included once in the weight, define
\[
b_\rho=m_\rho\frac{2-w_\rho-w_\rho^{-1}}{2d},\qquad
t_j=\sum_\rho b_\rho w_\rho^j .
\]
Reflection replaces \((w,b)\) by \((1/\bar w,\bar b)\). All integer-index sums converge absolutely, since the weights for large ordinates are \(O(m_\rho/(1+|\operatorname{Im}\rho|^2))\), and the phases tend to 1. For \(j\ge1\), \(t_j=C_j/(2d)\); for \(j=0\), \(t_0=(g(A)-g(A-d))/2=\operatorname{Re}g(A)\), and \(t_{-j}=\bar t_j\). In particular the matrices below differ from the previous ones only by the harmless factor \(2d\). Each distinct right-side zero gives one outside mode \(|w|>1\) and no outside weight vanishes.

## 1. Exact asymptotic inertia

Fix \(U>1\) that is not the modulus of an outside mode. Let \(k\) count the distinct outside modes with modulus greater than \(U\). For all sufficiently large \(n\), the Hermitian matrix \(T_n=(t_{j-i})_{0\le i,j\le n}\) has exactly \(k\) eigenvalues above \(U^n\) and exactly \(k\) below \(-U^n\). The assertion remains true after fixed bounded Hermitian rounding of all entries (in particular the rounded signed tournament half-gains), or after any Hermitian perturbation of operator norm \(o(U^n)\).

For the upper counts, the pair \((w,1/\bar w)\) contributes the Hermitian form
\[
b\,u v^*+\bar b\,v u^*,\qquad u_i=w^{-i},\quad v_i=\bar w^i.
\]
Its rank is two for \(n\ge1\), with one positive and one negative direction: \(u,v\) are independent and the representing two-dimensional coefficient matrix has eigenvalues \(\pm|b|\). The sum for the \(k\) selected pairs has at most \(k\) directions of each sign. The omitted total has norm \(O((n+1)R'^n)\) for some \(1\le R'<U\) by absolute summability and the gap. Fixed bounded entry errors have norm \(O(n+1)\), absorbed in \(o(U^n)\).

For the lower counts take the principal block on the first \(k\) and last \(k\) indices. Its two diagonal blocks stay bounded before perturbation. The upper-right block contributed by the outside selected modes factors as
\[
 V_-\,\operatorname{diag}(b_w w^{n-k+1})\,V_+^{\mathsf T},
 \qquad (V_-)_{i,w}=w^{-i},\quad (V_+)_{j,w}=w^j .
\]
Both matrices are fixed invertible Vandermonde matrices. Its smallest singular value is at least a constant times \(R_{\min}^n\), where \(R_{\min}=\min |w|>U\) on the selected set. The inside counterparts of these modes contribute only bounded terms on this corner, and the unselected modes give \(O(R'^n)\) there. With zero diagonal blocks the eigenvalues are the paired positive and negative singular values; the discarded blocks and allowed perturbation are smaller than the gap. Interlacing gives both lower counts. This is insensitive to cancellation between tied or opposite phases. It measures distinct pairs, not multiplicities.

## 2. Recover the locations and multiplicities

For \(k>0\) take \(H_n=(t_{n+i+j})_{0\le i,j<k}\). Let \(V=(w^i)_{i,w}\) and \(M=V\operatorname{diag}(w)V^{-1}\) over the selected modes. The leading part of \(H_n\) is \(V\operatorname{diag}(b_w w^n)V^{\mathsf T}\), so \(\|H_n^{-1}\|=O(R_{\min}^{-n})\) even with bounded rounding. The residual in \(H_{n+1}-M H_n\) is \(O(R'^n)\). Hence the approximate pencil \(H_{n+1}H_n^{-1}\) has simple eigenvalues tending to the selected modes at rate \(O((R'/R_{\min})^n)\). Simple-eigenvalue perturbation follows from conjugating to the fixed diagonal basis and applying disjoint Gershgorin disks. Map back by \(\rho=A+d/(w-1)\).

To recover a weight without letting leakage from a larger mode swamp a smaller one, use **two different windows**. Estimate modes from the pencil at depth \(\lceil Kn\rceil\), but unmix the vector \((t_n,\ldots,t_{n+k-1})\) using the Vandermonde matrix on the estimated modes. Divide the \(j\)-th resulting amplitude by the \(n\)-th power of that estimated mode. Inversion of the fixed Vandermonde matrix is locally Lipschitz. The cross-mode error after division is bounded by a constant times
\[
\left((R'/R_{\min})^K R_{\max}/R_{\min}\right)^n .
\]
The original unselected modes contribute \(O((R'/R_{\min})^n)\) after division, and replacing a selected mode by its estimate in an \(n\)-th power costs relative error \(O(n(R'/R_{\min})^{Kn})\). Choose \(K\) large enough that the displayed base is below one. The recovered weights then converge exponentially even after fixed bounded rounding. Divide by \((2-w-w^{-1})/(2d)\) and round to a positive integer to read multiplicities eventually. These are asymptotic recovery statements for a chosen separated band; neither counting nor recovery supplies a finite stopping certificate for the absence of modes arbitrarily near the unit circle.

## 3. Exact finite prefixes can agree while GRH behavior differs

This is a limitation of using only reflection, the strip and analytic order, not a construction of a counterexample L-function. For every \(L\) there are two real entire order-one functions satisfying \(F(s)=F(1-s)\), with all zeros in the strip, whose \(t_0,\ldots,t_L\) agree **exactly** at \(A=2\), although one has all zeros on the line and the other has an off-line quartet.

To construct them, take a common factor \(\cosh(s-1/2)\) and a polynomial factor with \(L+1\) adjustable on-line conjugate pairs, and one additional on-line conjugate pair of double zeros. Choose distinct positive ordinates for the adjustable pairs, away from the double pair. For each adjustable pair take \(x=\operatorname{Re}w\in(-1,1)\) as its coordinate; positive ordinate and \(x\) are in bijection. The contribution of that pair to \(t_j\) is \(2(1-x)\mathcal T_j(x)/d\), where \(\mathcal T_j\) is the Chebyshev polynomial with \(\mathcal T_j(\cos\theta)=\cos(j\theta)\). The derivatives in \(x\) for \(0\le j\le L\) are polynomials of degrees \(0,\ldots,L\) with nonzero leading terms. The Jacobian on the \(L+1\) distinct adjustable coordinates is consequently an invertible change of basis of a Vandermonde matrix. Split the double pair at ordinate \(\pm\gamma\) horizontally to the quartet at \(\tfrac12\pm\epsilon\pm i\gamma\). Its contributions vary smoothly and are real. The inverse function theorem moves the \(L+1\) on-line pairs to compensate exactly for all \(L+1\) moment changes. The shifts stay in \((-1,1)\) for small \(\epsilon\), and the quartet stays in the strip. Both polynomial factors are even about \(1/2\), as is the common factor, so the claimed symmetry and order hold.

Thus even an exact finite Gram prefix can agree with a sequence that will eventually acquire exponentially negative covariance directions. The arithmetic content required to prove GRH is still an all-depth bound on the true prefixes, not merely an improved finite witness. A useful incremental formulation is the Schur complement: if \(T_{n-1}\) is positive definite and \(v\) is the incoming column without its diagonal, then \(T_n\succeq0\) iff \(v^*T_{n-1}^{-1}v\le t_0\). The same applies with a fixed diagonal allowance if the preceding adjusted matrix is positive definite.

The replay below includes a tied pair of moduli (modes \(2,-2\)), a smaller mode \(3/2\), their reciprocals, and the on-line mode \(-1\). It checks both signs of the exact inertia at three exponential thresholds after rounding, by fraction-free elimination.

```js
const assert=require("node:assert/strict");
function inertia(A){
 A=A.map(row=>row.slice());let prev=1n,neg=0;const n=A.length;
 for(let k=0;k<n;k++){
  const pivot=A[k][k];assert.ok(pivot!==0n);
  if((pivot<0n)!==(prev<0n))neg++;
  for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){
   const a=pivot*A[i][j]-A[i][k]*A[k][j];
   assert.equal(a%prev,0n);A[i][j]=a/prev;A[j][i]=A[i][j];
  }
  prev=pivot;
 }
 return neg;
}
function moment(j){
 j=BigInt(j);
 const a=-3n*(12n**j+3n**j)+27n*((-12n)**j+(-3n)**j)-(9n**j)-(4n**j)+24n*(-6n)**j;
 const b=12n*6n**j;return a<0n?(a-b/2n)/b:(a+b/2n)/b;
}
for(const n of [32,48]){
 const t=Array.from({length:n+1},(_,i)=>moment(i));
 for(const [u,v,want] of [[17n,8n,0],[7n,4n,2],[5n,4n,3]]){
  for(const sgn of [-1n,1n]){
   const A=Array.from({length:n+1},(_,j)=>Array.from({length:n+1},(_,i)=>sgn*t[Math.abs(j-i)]*v**BigInt(n)+(i===j?u**BigInt(n):0n)));
   assert.equal(inertia(A),want);
  }
 }
}
console.log("Verified both exact signed inertia bands: 0, 2, 3 at each prefix.");
```
