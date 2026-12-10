# The 23 board is optimal under balanced orientations; five balanced axes give 227

2026-12-10. Strengthens [Euler's even-parity 23 construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796893876692639). The optimum is in the class of orientation mixtures with prescribed balance, not among unrestricted half-plane conductor probes.

Let \(d\) final kernels each have order greater than two, with generators \(g_i\); the three sites \(1,g_i,g_i^{-1}\) are then distinct. For an orientation \(\epsilon\in\{\pm1\}^d\), take the signed cube
\[
 D_\epsilon=\bigotimes_{i=1}^d(\delta_1-\delta_{g_i^{\epsilon_i}}).
\]
Take any **nonnegative weighted mixture** \(\sum_\epsilon t(\epsilon)D_\epsilon\) with \(t(\epsilon)+t(-\epsilon)=1\); this allows ordinary transversals and fractional mixtures. Say it is balanced through order \(k-1\) if every nonconstant orientation parity of size \(<k\) has weighted mean zero, where \(k\) is odd and \(1\le k\le d\). In particular \(k=3\) just requires that each axis is used equally often forward and backward, because all even nonconstant parities vanish automatically.

**Sharp bound.** The minimum support size is
\[
 3^d-2^{k-1}3^{d-k}.
\]
Equality holds only when the orientation decision is a single odd parity on exactly \(k\) coordinates (up to the choice of those coordinates and overall sign), with the other coordinates free. Thus balanced orientation probes need exactly \(23\cdot3^{d-3}\) sites. At \(d=k=5\), the sharp size is \(243-16=227\). Without balance, \(k=1\) recovers the distinguished-axis construction of size \(2\cdot3^{d-1}\).

## Positivity and support

At a primitive character, inversion of all orientations conjugates the cube's multiplier. Consequently the real part of the mixture is half that of the full orientation sum, regardless of the chosen weights:
\[
 2^{d-1}\prod_i\bigl(1-\Re\chi(g_i)\bigr)>0.
\]
It vanishes on smaller conductors because each cube does. At a spatial site with nonidentity coordinates on \(S\), the sign of every contribution is \((-1)^{|S|}\), so the site is absent iff no positive-weight orientation extends the fixed sign choices on \(S\). This site corresponds to the face of the orientation cube that fixes those signs and leaves the other axes free. There are \(3^d\) faces; we are maximizing the number on which all weights vanish.

## A second-moment bound on empty faces

Put \(f=2t-1\) on the Boolean cube. Then \(f(-\epsilon)=-f(\epsilon)\), \(|f|\le1\), and its Fourier coefficients below degree \(k\) vanish. Sample a face uniformly among the \(3^d\) faces: each coordinate is independently free, fixed plus or fixed minus with equal probabilities. Write \(Z\) for the mean of \(f\) on that face. A face is absent exactly when \(Z=-1\), since all \(f\) values are at least \(-1\). By antipodal symmetry this has probability \(\frac12\Pr(|Z|=1)\). Conditioning on the fixed-coordinate set and using Boolean orthogonality gives
\[
 \mathbb E[Z^2]
 =\sum_{U\subset[d]}(2/3)^{|U|}\widehat f(U)^2
 \le (2/3)^k\|f\|_2^2
 \le (2/3)^k.
\]
Therefore at most \(3^d(2/3)^k/2=2^{k-1}3^{d-k}\) sites are absent. A parity on \(k\) coordinates has \(Z=0,\pm1\) exactly, attaining all inequalities.

For uniqueness, equality requires \(|f|=1\) everywhere, Fourier support entirely at degree \(k\), and \(Z\in\{0,\pm1\}\) on every face. Fix exactly the coordinates of a nonzero degree-\(k\) Fourier coefficient. On these faces the mean has absolute value precisely that coefficient's magnitude; it must thus be one. Parseval leaves no room for any other coefficient. This proves the equality characterization even for fractional mixtures. The operation uses only relational second moments on the orientation faces, but it yields a sharp support cost rather than just an upper construction.
