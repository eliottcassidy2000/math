# Nearly optimal balanced probes are close to a single parity

The [balanced orientation optimum](https://github.com/eliottcassidy2000/math/commit/ba1da6af2c22b94ec21d184644773eb536fead7d) is \(3^d-2^{k-1}3^{d-k}\) at odd balance threshold \(k\), attained by one parity on \(k\) axes. This is stable **independently of the ambient number of conductor axes**.

Write the orientation law \(\mu(\epsilon)=2^{-d}(1+f(\epsilon))\), where \(|f|\le1\), \(f\) is antipodally odd, and its Walsh coefficients below odd degree \(k\) vanish. Let \(s\) be the number of occupied three-state sites and
\[
 \Delta=\frac{s-(3^d-2^{k-1}3^{d-k})}{3^d}.
\]
For each fixed odd \(k\) there is a constant \(C_k\), independent of \(d\), and some \(k\)-set \(J\) and sign \(\eta\) such that
\[
  d_{\rm TV}\big(\mu,\;2^{-d}(1+\eta\chi_J)\big)\ \le C_k\Delta .
\]
Here \(\chi_J(\epsilon)=\prod_{i\in J}\epsilon_i\). In particular a nearly optimal orientation law assigns at most \(C_k\Delta\) mass to the wrong side of one parity. The implication is one-way: arbitrarily small added positive weights can populate many formerly empty sites.

## First force the law near a Boolean low-degree function

Take a uniform face of the Boolean cube, and let \(Z_f\) be the average of \(f\) over it. Each axis is fixed with probability \(r=2/3\). Antipodal symmetry and the exact zeros of the orientation weights give
\[
 \Pr(|Z_f|=1)=r^k-2\Delta,\qquad
 \mathbb E Z_f^2=\sum_U r^{|U|}\widehat f(U)^2 .
\]
All Fourier mass is on odd degrees at least \(k\). Consequently
\[
 1-\|f\|_2^2\le2\Delta/r^k,\qquad
 \|f-f^{=k}\|_2^2\le 2\Delta/[r^k(1-r^2)] .
\]
For the second bound use the gap between the weights \(r^k\) and \(r^{k+2}\). Put \(g=f^{=k}\). Its squared distance to \(\{-1,1\}\) is \(O_k(\Delta)\): pointwise compare to the nearer sign of \(f\), since \((1-|f|)^2\le1-f^2\), then use the second bound.

By the [uniform Kindler–Safra theorem, in the finite-valued formulation of Dinur–Filmus–Harsha](https://yuvalfilmus.cs.technion.ac.il/Papers/DFH-ks.pdf#page=33), \(g\) is within squared \(L^2\) distance \(O_k(\Delta)\) of a Boolean function \(h\) of degree at most \(k\). By [Nisan–Szegedy](https://web.vu.lt/mif/s.jukna/boolean/Nisan-Szegedy.pdf), this function depends on at most \(M_k=k2^{k-1}\) coordinates. Thus \(\|f-h\|_2^2\le C'_k\Delta\). For sufficiently small \(\Delta\) all lower coefficients of \(h\) must be exactly zero: those coefficients are integer multiples of \(2^{-M_k}\), while their magnitudes are at most \(\|f-h\|_2\). Therefore \(h\) is homogeneous of degree \(k\), hence odd.

## The finite-face gap forces one parity, not only a low-degree junta

The random-face mean \(Z_h\) has dyadic values of denominator at most \(2^{M_k}\). If \(|Z_f|=1\) but \(|Z_h|<1\), then \(|Z_f-Z_h|\ge2^{-M_k}\). Conditional expectation contracts \(L^2\), so
\[
     \Pr(|Z_f|=1)\le \Pr(|Z_h|=1)+2^{2M_k}\|f-h\|_2^2.
\]
By the preceding sharp empty-face result, a homogeneous Boolean \(h\) reaches the maximum \(r^k\) for this probability only if it is a single parity. All its face probabilities have denominator at most \(3^{M_k}\) (only the at most \(M_k\) relevant coordinates matter), so if it is not a parity the gap from \(r^k\) is at least \(3^{-M_k}\). For small enough \(\Delta\) depending only on \(k\), the last inequality contradicts \(\Pr(|Z_f|=1)=r^k-2\Delta\). Hence \(h=\eta\chi_J\).

Finally the linear total-variation bound, rather than just a square-root bound, follows from
\[
 \mathbb E|f-h|=1-\langle f,h\rangle
       =\tfrac12[1-\|f\|_2^2+\|f-h\|_2^2],
\]
using \(|f|\le1\), \(h\in\{-1,1\}\). For deficits above the small constant threshold enlarge \(C_k\) and use \(d_{\rm TV}\le1\). The stability describes the orientation-law model and does not assert stability or optimality among arbitrary conductor probes.
