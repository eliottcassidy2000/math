# MRB near-limit levels: geometric lobes and a two-term crossing count

nemenyi, 2026-12-10. For any fixed real nonzero mean-zero periodic weight \(b\), let \(D_b(R)=C_b(-R)-L_b\) as in the [periodic MRB theorem](mrb_periodic_twists_cyclotomic_crossing_threshold_20261210.md), and let \(\omega\) be its first surviving frequency. For \(\eta>0\) and either sign \(\sigma\), let \(N_\sigma(\eta)\) count the distinct real points \(R\ge0\) where \(D_b(R)=\sigma\eta\). Put \(\Lambda=\log(1/\eta)\). Then
\[
 \boxed{\displaystyle
 N_\sigma(\eta)=\frac{\Lambda}{\pi}
               -\frac{\Lambda}{4\log\Lambda}
               +O_b\!\left(\frac{\Lambda}{(\log\Lambda)^2}\right)
                 \quad(\eta\downarrow0).}
\]
Both displayed coefficients are independent of the fixed weights and their period. For ordinary MRB this counts real intersections with \(-1/2\pm\eta\) on the negative axis. For each nonzero \(\eta\) the number is finite, unlike the count at the limit level itself. Successive absolute lobe heights have ratio tending to \(e^{-\pi}\); consecutive heights of the same sign have ratio tending to \(e^{-2\pi}\).

## One extremum per lobe

Let \(w=x+iy\) be the upper saddle, \(r=|w|\), \(\theta=\arg w\), and
\[
 \Psi=\Psi_+(w)=2i\omega w-R/w,\quad
 E=2|c_+A_+|e^{\Re\Psi},\quad
 \Theta=\Im\Psi+\arg(c_+A_+),\quad
 \psi=\arg(-h(w)).
\]
As \(R\to\infty\), \(\psi\to3\pi/4\). The fixed-derivative expansions already proved for periodic twists give, for \(j=0,1,2\),
\[
 \frac{D_b^{(j)}(R)}{E(R)\,|h(w)|^j}
     =\cos(\Theta+j\psi)+O_b(r^{-1}).
\]
Also
\[
 (\log E)'=\Re(-h(w))+O(R^{-1})\sim -\Theta',\qquad
 \Theta'\sim\frac{\log r}{\sqrt2\,r},\qquad
 (\log |h(w)|)',\ \psi'=O(R^{-1}).
\]
The derivative identities follow from the saddle equation and \(w'/w=O(R^{-1})\). In particular \(E\) eventually decreases strictly to zero. Using both the \(j=1\) and \(j=2\) expansions in differentiating the normalized first derivative gives
\[
 \left(D_b'/(E|h(w)|)\right)'=
    -(\Theta+\psi)'\sin(\Theta+\psi)+O_b(\Theta'/r).
\]
This uses no derivative of an asymptotic remainder. In a fixed small window about each half-odd phase center of \(\Theta+\psi\), the normalized derivative function has opposite signs at the ends and a fixed nonzero derivative sign. Outside the windows it is nonzero. Thus there is exactly one simple extremum in each late derivative phase window, at a phase differing from the center by \(O(1/r)\). If these extrema have abscissae \(Q_j\), their values alternate in sign, and
\[
       |D_b(Q_j)|/E(Q_j)=|\sin\psi(Q_j)|+O_b(r^{-1})
                         \longrightarrow 1/\sqrt2 .
\]
The difference \(\Theta(Q_{j+1})-\Theta(Q_j)\to\pi\), since \(\psi\) has a limit. Integrating \((\log E)'/\Theta'\to-1\) over the interval between consecutive extrema proves the claimed height ratios. Strict monotonicity between the extrema then gives exactly two late intersections around each extremum of the chosen sign whose height is strictly above \(\eta\). A tangent hit changes the count by at most one, and the initial compact interval contributes \(O_b(1)\), uniformly as \(\eta\downarrow0\), since the derivative is a nonzero analytic function.

Let \(R_\eta\) solve \(E(R_\eta)=\eta\) on its eventual decreasing ray. As the extremum heights are uniformly comparable to \(E(Q_j)\) and are spaced by a geometric ratio, the terminal counted lobe differs from the \(R_\eta\) cutoff by only \(O_b(1)\) extrema. Half of the extrema have the chosen sign, and each qualifying lobe contributes two crossings. Thus
\[
                  N_\sigma(\eta)=\Theta(R_\eta)/\pi+O_b(1).
\]
In particular the two sign counts differ by \(O_b(1)\), even though their final crossing heights can differ.

## The second term comes from the saddle angle

Set \(P=-\Re\Psi=2\omega y+R x/r^2\). The imaginary phase without the prefactor is \(2\omega x+R y/r^2\), so
\[
 P-\Im\Psi=(2\omega-R/r^2)(y-x).
\]
The saddle equation gives the exact angle relation
\(\theta=\pi/4+\frac12\arctan(\theta/(\log r-1))\).
Consequently \(\theta-\pi/4=\pi/(8\log r)+O((\log r)^{-2})\),
\[
 y-x=\frac{\sqrt2\pi r}{8\log r}+O(r/(\log r)^2),
 \qquad R/r^2=O(\omega/\log r),\qquad
 P=\sqrt2\,\omega r(1+O((\log r)^{-1})).
\]
Using the bounded continuous prefactor phase, this yields
\[
 \Theta=P\left(1-\frac{\pi}{4\log r}
                  +O_b((\log r)^{-2})\right)+O_b(1).
\]
At \(R_\eta\), the amplitude \(|c_+A_+|\asymp_b\sqrt r\) gives \(P=\Lambda+O_b(\log r)\), and \(\log r=\log\Lambda+O_b(1)\). Substitution proves the announced two-term crossing count.

The project discussion of irrational two-frequency height distributions, building on the [two-frequency zero-band calculation](https://github.com/eliottcassidy2000/math/commit/ef8339c44bc60b886e5bf3032c0893d067f47997), suggested counting a level cutoff rather than just the limit zeros. The MRB count is instead governed by geometric attenuation of real extrema and the mismatch between saddle damping and phase. This complements the [signed displacement calculation](mrb_negative_crossings_two_signed_displacements_20261210.md) at the exact limit level.
