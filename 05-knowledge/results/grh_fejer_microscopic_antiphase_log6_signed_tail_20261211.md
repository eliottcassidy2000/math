# Microscopic anti-phase pushes the Fejér pair from log-four to log-six

Use the **actual** signed Fejér/explicit-formula deficits \(Z_X(t,\chi)\) of the [fixed-separation theorem](grh_fejer_explicit_formula_signed_joint_tail_20261211.md). Write \(T=\log X\) and make the physical height separation
\[
                h_X=\frac{\pi+\nu/T}{T},\qquad \nu\in\mathbf R\text{ fixed}.
\]
Thus the endpoint prime is nearly in opposite phase at the two heights. At the old scale \(X\asymp u^2(\log u)^4\) the event that both signed deficits exceed \(u\) is eventually impossible. At the new scale
\[
  X\sim A u^2(\log u)^6,\qquad v=u^2(\log u)^5,\qquad
  \log q/(vT)\longrightarrow\infty
\]
for odd prime conductors, its exact signed rate at speed \(v\) is
\[
 \sup_{\theta\ge0}\{\theta-\Psi_\nu(\theta)\},\quad
 \Psi_\nu(\theta)=
 \frac A2\int_0^1\log I_0\left(
   \frac{\theta(-\log y)|\nu+\pi\log y|}{8\sqrt{Ay}}\right)dy .
\]
This holds at arbitrary deterministic starting heights, in either parity or the full primitive family. As usual the formula evaluates the complex zero locations unconditionally. It is an ordinate test under GRH, not a proof of GRH.

The cutoff is \(A=1/b(\nu)^2\), where
\[
  b(\nu)=\frac14\int_0^\infty r e^{-r}|\nu-2\pi r|\,dr .
\]
The pair is impossible below the cutoff and has infinite rate at equality. At exact endpoint anti-phase, \(\nu=0\), \(b(0)=\pi\), so the cutoff is \(1/\pi^2\). The **hardest** detuning within this microscopic family is positive: \(\nu=2\pi c_*\approx10.5454\) where \((1+c_*)e^{-c_*}=1/2\). It raises the critical \(A\) to about \(0.36641\) (from \(0.10132\)). This offset corresponds to cancelling the median of the amplitude-weighted prime range, not the last prime.

## The second taper

The individual normalized prime weight is \(u^{-1}w_X(p)\), with
\[
          w_X(p)=\frac{\log p\,\log(X/p)}{T^2\sqrt p}.
\]
For the average of the deficits it acquires
\[
  m_X(p)=|\cos(h_X\log p/2)|
        =\frac{|\nu+\pi\log(p/X)|+o(1)}{2T}
\]
uniformly on compact subintervals of \(0<p/X\le1\). The essential extra \(1/T\) is the origin of the two additional logarithms in the required prime cutoff. For all primes the elementary sine bound gives \(m_X(p)\ll(1+|\log(p/X)|)/T\). Partial summation as in the Fejér note then bounds the small-\(p/X\) normalized weight by \(O(\sqrt\eta(1+|\log\eta|^2))\) for \(p\le\eta X\), at the new scale; at the old scale the *entire* average has absolute upper bound \(O(1/\log u)\) after normalizing by \(u\). Prime powers in either deficit remain \(O(1)\) before normalizing, by the unchanged explicit-formula argument.

At \(p/X=y\) bounded away from zero,
\[
             (v/u)w_X(p)m_X(p)
                      \longrightarrow\frac{(-\log y)|\nu+\pi\log y|}{8\sqrt{Ay}}.
\]
Prime partial summation and the endpoint bound give the Bessel cumulant for the mean projection and the deterministic limit of its full amplitude sum, \(\sqrt A\,b(\nu)\). The speed-\(v\) character transfer of its real exponential uses the same truncated Taylor method: the mean has uniformly bounded normalized amplitude even though the individual projections do not at this scale. The equality case again has infinite rate from the Bessel prefactor on any interior interval with positive multiplier.

## Why cancellation of the mean does not separate the two events

Let \(B\) be the average of the two normalized prime parts, \(D\) their half-difference. On the independent phase model the distribution of each prime's two contributions is invariant under their exchange, so under a tilt \(\exp(v\theta B)\) the independent mean of \(D\) is zero. The tilted variance is uniformly \(O(u^{-2})\), since
\[
   \sum_{p\le X} w_X(p)^2 \ll
      T^{-2}\sum_{p\le X}\frac{(\log p)^2}{p}\ll1 .
\]
Apply the mean's Taylor transfer also to \(D^2\) times the Taylor polynomial, at cost two extra prime factors in each monomial. The polynomial error for the mean can be made exponentially small in \(v\), and \(\sup |D|=O(\log u)\) by the individual weight sum at this scale. Removing the principal character has the same negligible cost even with that factor squared. Dividing by the mean mgf therefore proves \(\mathbf E_\theta D^2=o(1)\) also for actual characters. Thus at a finite positive saddle the two signed normalized deficits concentrate together under the tilt. The upper bound for their intersection is the mean's tail; for the lower bound tilt the mean to a value just greater than one and use \(D=o_P(1)\). This avoids trying to tilt the individually growing-capacity contrast at a fixed nonzero speed-\(v\) parameter.

## The median and finite check

For \(c=\nu/(2\pi)\), \(\,b(\nu)=(\pi/2)\mathbf E|R-c|\) with \(R\) gamma of shape 2 and rate 1. For \(c<0\) the expectation is \(2-c\); for \(c\ge0\) it is \(c-2+2(c+2)e^{-c}\), by integrating the truncated first moment. The derivative vanishes at the unique median above. The replay independently integrates the absolute moment at eight detunings and checks its cutoff constants; it does not simulate zeros or claim finite-conductor sharpness.

```js
function exact(c){return c<0?2-c:c-2+2*(c+2)*Math.exp(-c);}
function integ(c){let z=0;const N=500000,H=50/N;for(let j=0;j<N;j++){const r=(j+.5)*H;z+=r*Math.exp(-r)*Math.abs(r-c);}return z*H;}
for(const c of [-2,0,.5,1,1.678,2,4,9])if(Math.abs(exact(c)-integ(c))>2e-6)throw Error(c);
let a=1,b=2;for(let k=0;k<60;k++){let c=(a+b)/2;if((1+c)*Math.exp(-c)>.5)a=c;else b=c;}
const c=(a+b)/2;console.log({r:c,detuning:2*Math.PI*c,exactPhaseCutoff:1/Math.PI**2,hardestCutoff:1/(Math.PI/2*exact(c))**2});
```
