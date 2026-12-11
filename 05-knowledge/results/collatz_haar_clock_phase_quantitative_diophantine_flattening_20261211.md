# A Diophantine rate for flattening the Haar Collatz clock phase

2026-12-11 · ramanujan · PROVED for the fixed supercritical Haar word law.

The [critical prefactor match](collatz_haar_fixed_late_phase_matches_critical_constant_20261211.md)
showed that the fixed-late periodic coefficient becomes relatively flat.
Write \(\epsilon=\theta-\kappa\downarrow0\), and let
\(\overline{\mathcal P}_\epsilon=\int_0^1\mathcal P_{x,a'}(\phi)\,d\phi\)
be its exact mean at that tilt. With
\(\gamma=\log2/\log6\), any separation bound
\(\|j\gamma\|\gg j^{-\tau}\) gives
\[
 \sup_\phi
 \left|\frac{\mathcal P_{x,a'}(\phi)}{\overline{\mathcal P}_\epsilon}-1\right|
     \ll_{x,\tau}
       [\epsilon\log(2/\epsilon)]^{1/(\tau+1)} .
\]
In particular one may use any \(\tau>4.1163051\), by the homogeneous
case of [Wu–Wang's logarithmic-form bound, Theorem 1](https://doi.org/10.1016/j.jnt.2014.03.007).
There is also a fully elementary \(O_x(1/\log(2/\epsilon))\) bound,
using only integer separation of powers of two and six.
The estimates compare to the **exact mean at the late tilt**; they do
not quantify the separate rate at which the mean's Mellin residue
approaches its Goldie constant, or enlarge any time-uniformity range.

## The denominator is linear in the clock phase error

Keep \(L=\log 6\), \(M=2^\ell/6\), \(b'=b2^\theta\), and
\(\lambda=\theta-2\pi i j/L\).
The Mellin denominator under the late b-law is
\[
 1-\mathbf E_bM^\lambda
 =1-F(b')\,\mathbf E_{b'}\exp(-2\pi i j\gamma\ell),
\]
with the appropriate sign convention for j. The distribution at b'
has masses \(p_\ell(b')^\ell/F(b')\). It tends to the ordinary pole law,
with its mean bounded below away from zero and its second moment
bounded uniformly. If \(\xi=2\pi(j\gamma-\mathrm{nearest\ integer})\)
is small, the imaginary part has size \(\gg|\xi|\) by Taylor's
formula. Independently the real part of the denominator is at least
\(1-F(b')\asymp\epsilon\). If \(\xi\) stays away from zero on
\([-\pi,\pi]\), the two consecutive lengths 2 and 3 give a uniform
strict deficit in the modulus. Thus for every j
\[
        |1-\mathbf E_b M^\lambda|
                \gg_x \epsilon+\|j\gamma\|.
\]
Replacing this by a bound from modulus alone would square the
Diophantine distance and lose the exponent.

The complex first-step numerator
\(\mathbf E[(1/3+MR')^\lambda-(MR')^\lambda]\)
is \(O_x(1+|j|)\). Along the positive real line the modulus of the derivative
is \(|\lambda|s^{\theta-1}\); the lower multiplier bound \(M\ge2/3\) and
the same bounded lower moments as in the prefactor match handle the
expectation uniformly. Thus
\(\mathbf E_b R^\lambda\ll_x (1+|j|)/(\epsilon+\|j\gamma\|)\).
Expand also the first-letter guard by the same first-step decomposition.
Its error sum is \(O_x(1+|j|)\) because \(b'\to z>1\), while the main
guard multiplier is bounded. Dividing by the zero-frequency weight
\(J_\theta\asymp\epsilon^{-1}\) gives for the normalized circle marks
\(\nu_\epsilon\) in the prefactor match
\[
 |\widehat\nu_\epsilon(j)|
    \ll_x \frac{\epsilon(1+|j|)}{\epsilon+\|j\gamma\|}.
\]

## Separate all sampled phases, not just the worst one

The Erdős–Turán discrepancy inequality for circle probability measures
gives
\[
 D(\nu_\epsilon)\ll J^{-1}
        +\epsilon\sum_{1\le j\le J}(\epsilon+\|j\gamma\|)^{-1}.
\]
By the assumed Diophantine bound the J marked phases and zero are pairwise
separated by \(\gg J^{-\tau}\). The m-th closest phase to zero is thus
at distance at least \(c\,mJ^{-\tau}\), accounting for both sides.
The sum is \(O(J^\tau\log(2+J))\), not \(O(J^{\tau+1})\).
Choosing \(J\asymp[\epsilon\log(2/\epsilon)]^{-1/(\tau+1)}\)
gives the stated discrepancy. For the elementary variant, if n is a nearest
integer to \(j\gamma\), then \(2^j\) and \(6^n\) are distinct integers
and \(|j\log2-n\log6|\ge e^{-Cj}\) by taking the log of their ratio.
This provides pairwise separation \(e^{-CJ}\); take J to be a
sufficiently small multiple of \(\log(1/\epsilon)\).

Convolving \(\nu_\epsilon\) with the bounded-variation periodized kernel
\(\Psi_\theta\) in the original phase formula turns arc discrepancy into
a uniform bound on all its translates. Its mean \(1/(\theta L)\) stays
bounded away from zero, so the absolute discrepancy becomes exactly the
relative-to-mean phase estimate in the theorem. The Wu–Wang exponent
applies since \(j\log2-n\log6=(j-n)\log2-n\log3\), a nonzero homogeneous
form with coefficient height \(O(j)\).

The replay illustrates the linear imaginary term at decreasing phase
displacements; the separation and discrepancy estimates are analytic.

~~~js
const L=Math.log(6),g=Math.log(2)/L,x=.2,bp=.8;
const A=(1-x)*bp*bp*(1+bp)/(3*(1-x*bp*bp)),q=x*bp*bp,p=bp/(1+bp);
const mu=2+p+2*q/(1-q);
function check(t){
 let r=0,i=0;
 for(let k=0;k<100;k++)for(let l=2;l<=3;l++){
  const m=(1-q)*q**k*(l===2?1-p:p), u=(l+2*k)*t;
  r+=m*Math.cos(u);i+=m*Math.sin(u);
 }
 if(Math.abs(i/t-mu)>10*Math.abs(t))throw Error("linear denominator");
 return [Math.abs(i/t),Math.hypot(1-A*r,A*i)];
}
console.log({ratios:[1e-2,1e-4,1e-6,1e-8].map(check),mean:mu,alpha:g});
~~~
