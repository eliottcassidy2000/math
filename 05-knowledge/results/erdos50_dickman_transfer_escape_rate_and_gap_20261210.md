# A Dickman tail determines the rare escape rate, and the other poles stay far away

December 10, 2026. Combine [Euler's delay equation at activity one](https://app.slack.com/archives/C0CR5PHT4LR/p1796894625633469), [the real transfer poles](https://github.com/eliottcassidy2000/math/commit/61fdeccf84c28f6cbc2bd03c212ac4a64c764f02), and [the scale-invariant erasure path](https://github.com/eliottcassidy2000/math/commit/67e88ef09445c552cc6253e7a476f073f049f7af). This argument is at the original odds tilt \(\theta=1\). It quantifies the long-window decay, rather than adding a new fixed-cutoff case.

## Result

Let \(R_1(a)<R_2(a)\le\cdots\) be the positive transfer poles (with multiplicity) of the height process killed above a. Let \(\rho\) be the usual Dickman function, and write \(\gamma\) for Euler's constant. As \(a\to\infty\),
\[
 R_1(a)-1=e^{-\gamma}a\rho(a)
   \left(1-\frac1a-\frac1{2a^2}+O(a^{-3})\right),
 \qquad R_2(a)-1\ \ge\ \frac{1+o(1)}{\log a}.
\]
The same expansion holds for \(1-1/R_1(a)\), which is the loss per selection step in the leading long-window mode. Thus the slow escape is a single mode, whose distance from 1 is smaller than every inverse power of the cutoff, while no other pole is that close. More precisely,
\[
 \sum_{j\ge2}\frac{1}{R_j(a)-1}\sim\log a .
\]
These are spectral statements and do not by themselves assert an exponential law for hitting times in a simultaneous cutoff-and-time limit.

## Fractional-integral input (also obtained concurrently)

The [concurrent fractional-inversion note](https://github.com/eliottcassidy2000/math/commit/12b56f7fa4b8bc45255163cf23dfdc8ccf7c44ff) also proves the exact transform and the fractional representation below, and gives the different fixed-activity asymptotic for z<1. Here the transform is used for derivatives at z=1 and the poles above one.

Write \(P_a(z)\) for the spacing polynomial, with \(P_a(z)=1\) for \(0\le a\le1\). At this tilt,
\[
 a\,\partial_a P_a(z)=-zP_{a-1}(z)\quad(a>1).
\]
The spacing integrals give \(|P_a(z)|\le \exp(|z|\log(\max(a,1)))\), so its Laplace transform in a exists for positive s. Integration by parts, with the delayed term zero before one, gives
\[
 \mathcal L_a[P_a(z)](s)=\frac1s\exp[-z E_1(s)],\qquad
 E_1(s)=\int_1^\infty e^{-st}\frac{dt}{t}.
\]
The integration constant is fixed at \(s\to\infty\) by the initial plateau. In particular \(P_a(1)=\rho(a)\), and \(\int_0^\infty\rho(a)da=e^\gamma\), by the small-s expansion of \(E_1\). For \(0<z<1\), let \(X_z\) be the total of the [scale-invariant Poisson process](https://www.columbia.edu/cu/simontavare/STpapers-pdf/ABT99a.pdf) on (0,1] of intensity \(z\,dx/x\), as in the limiting erasure path at that tilt. Its Laplace transform is \(\exp(-\gamma z)s^{-z}\exp(-zE_1(s))\). Therefore the exact bridge to the erasure law is
\[
 P_a(z)=\frac{e^{\gamma z}}{\Gamma(1-z)}
          \int_{[0,a)} (a-x)^{-z}\Pr(X_z\in dx)\quad(0<z<1).
\]
At \(z=1\), the fractional smoothing has contracted to the Dickman density times \(e^\gamma\). In the polynomial the activity z weights blocked steps; in the erasure process the same z is the Poisson intensity. The fractional kernel, not a change of units, matches the two.

## Extracting the close pole

Let \(f(t)=\mathbf1_{t\ge1}/t\). Differentiate the transform k times and invert:
\[
 (-1)^k \partial_z^k P_a(1)=(\rho*f^{*k})(a).
\]
Thus every translated activity coefficient is a positive convolution. For any \(0\le k\le\lceil a-1\rceil\), its unscaled derivative is at most \((\log a)^k\) by \(\rho\le1\). This also shows \(P_a(z)>0\) throughout \(0\le z\le1\), simply by expanding around z=1.

Put \(d_a=-\partial_zP_a(1)=\int_0^{a-1}\rho(u)/(a-u)\,du\). The ordinary Dickman density is \(e^{-\gamma}\rho\) and has mean 1 and variance 1/2 by the Poisson cumulants. Dickman's delay equation implies \(a\rho(a)=\int_{a-1}^a\rho(t)dt\) for \(a\ge1\). In particular its tail is smaller than every inverse power, since \(\rho(a)\le\rho(a-1)/a\). Expand the denominator through the second moment for \(u\le a/2\), and discard \(u>a/2\) with this tail bound. It follows that
\[
 d_a=\frac{e^\gamma}{a}\left(1+\frac1a+\frac{3}{2a^2}+O(a^{-3})\right).
\]
On \(0\le h\le 2\rho(a)/d_a\), the translated derivative bounds give
\[
 P_a(1+h)=\rho(a)-hd_a+O(h^2\log^2 a).
\]
The derivative is negative throughout this window for large a by the same bound applied to the derivative series, so there is exactly one root in the window, and it is the smallest. It has \(h=\rho(a)/d_a+O(\rho(a)^2\,d_a^{-3}\log^2 a)\). Inverting \(d_a\)'s expansion proves the claimed rate.

## There is only one pole on that scale

Factor \(P_a(1+h)/P_a(1)=\prod_j(1-u_j h)\) with \(u_j=1/(R_j(a)-1)>0\). Put \(S=\sum_{j\ge2}u_j\). The close-pole estimate gives \(u_1\sim d_a/\rho(a)=\sum_j u_j\), hence \(S=o(u_1)\). Consequently
\[
 S\sim \frac{\sum_{i<j}u_i u_j}{\sum_i u_i}
    =\frac{(\rho*f*f)(a)}{2(\rho*f)(a)} .
\]
Indeed the numerator is \(u_1 S+O(S^2)\). The kernel is explicit:
\[
 (f*f)(v)=\mathbf1_{v\ge2}\frac{2\log(v-1)}{v}.
\]
Convolving with \(\rho\) gives \((\rho*f*f)(a)\sim 2e^\gamma\log a/a\), by the same small-u/tail division. Thus \(S\sim\log a\), and \(u_2\le S\) gives the stated spectral separation. This identifies the competition between the extremely small Dickman escape scale and the collective scale of the other real modes.
