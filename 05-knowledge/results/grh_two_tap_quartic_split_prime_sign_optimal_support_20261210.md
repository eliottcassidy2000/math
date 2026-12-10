# Two taps suffice for the normalized quartic split-prime sign

December 10, 2026. Simplifies the [cubic split-prime criterion](grh_single_split_prime_sign_cubic_knots_20261210.md) and the [polylogarithmic quartic amplification](https://github.com/eliottcassidy2000/math/commit/7954527f66bcd65a60c369e55b76d254933f9bd4). A translation of the filter in log-scale supplies all the conductor suppression needed; an averaged window is not required. The support cost for this type of uniform attenuation is sharp including the exponent 4.

## Two taps, or three if the central contributions must vanish exactly

As before \(C_q(X)=\sum_{p\equiv1\bmod q}\log p\,(1-p/X)_+\), \(q\ge2\). Choose an integer \(M=\lceil C\log(q+3)\rceil\) for a sufficiently large absolute C, and let \(A=M^4\). Then RH for every primitive character of conductor dividing q, including zeta, is equivalent to the eventual inequality
\[
 \frac{16C_q(Am^4)-C_q(16Am^4)}{8M^3}+\frac{m^2}{2}\ge0 .
\]
This is one sign at each integer quartic knot; common rational rounding of \(\log p\) within \(m^{-8}\) is allowed. The multiplier is
\[
 H(s)=A^{s-3/4}\frac{16-16^s}{8}.
\]
It is normalized to \(H(3/4)=1\), has the principal pole null at 1, has no zeros in \(1/2<\Re s<1\), and is real positive for real s there. If one additionally wants to **kill** squares and central zeros rather than absorb them, multiply the base factor by \((16^s-4)/4\). This gives the three taps
\[
 \frac{-C_q(256AX)+20C_q(16AX)-64C_q(AX)}{32M^3},\quad X=m^4,
\]
with the same cutoff order and same test margin. Both choices use only the residue-one prime stream.

On the critical line the factor \(A^{s-3/4}\) has absolute value \(M^{-1}\); the base factors stay uniformly bounded there. The same uniform zero count and Riesz weight as in the cubic note therefore bound the normalized residue amplitude by \(O(\log(q+3)/M)\), without splitting ordinates, amplifying moments, or averaging. For the two-tap version prime squares contribute, before filtering, \(b_q\sqrt X+o_q(\sqrt X)\) with \(0\le b_q\le 2/3\), since \(b_q=(2/3)\#\{u\in(\mathbb Z/q)^\times:u^2=1\}/\varphi(q)\). Their normalized filtered amplitude is \(O(1/M)\). The three-tap multiplier instead kills this term exactly. Higher powers contribute \(o_q(\sqrt X)\). Take C large enough that these total normalized absolute contributions are less than \(1/4\), proving the sign under GRH.

Conversely the quartic chord interpolation uses Brun–Titchmarsh exactly as in the preceding note: eventual signs at integer knots imply positivity on the real tail after adding some fixed \(M_q'\sqrt X\). For completeness, at a single dilation the curvature of \(X C_q(aX)\) over a physical gap \(h=O(X^{3/4})\) is bounded by h times the total log weight of primes in the corresponding short interval, \(O_{q,a}(h)\); after division by X this is \(O_{q,a}(\sqrt X)\). None of the multipliers vanish at an off-line pole, and a real zero still has negative residue in the Mellin transform of the alleged nonnegative tail. The cutoff proof using Landau's theorem is thus unchanged. This is not an unconditional sign estimate.

## Direct support and tap-count lower bounds

Consider any finite dilation multiplier \(F(s)=\sum_{j=1}^J c_j a_j^s\) with \(1\le a_j\le e^R\) and \(F(3/4)=1\). The analytic function \(e^{-R(s-1/2)}F(s)\) is bounded in \(\Re s\ge1/2\) because each exponent \(a_j e^{-R}\) is at most 1. The maximum bound for bounded analytic functions in a half-plane gives
\[
     1\le e^{R/4}\sup_{t\in\mathbb R}|F(1/2+it)|.
\]
One may prove the boundary bound by mapping to the disk and using its Poisson bound; the single boundary point at infinity does not affect the bound. Therefore universal attenuation \(O(1/\log(q+3))\) on the *whole* line at this normalization necessarily uses \(R\ge4\log\log(q+3)-O(1)\). The shift above attains that with \(R=\log(256)+4\log M\) or less. This barrier is deliberately about the full-line supremum, not every conceivable filter that prices only the actual zeros.

With no external principal-term subtraction, at least two taps are required for \(F(1)=0\). Requiring also \(F(1/2)=0\) takes at least three: a nontrivial two-term exponential sum with distinct positive dilation factors can have at most one real root. The formulas achieve these two minima. More generally Rolle's theorem after factoring out the smallest exponent bounds the total real-root multiplicity by \(J-1\), which explains why an exact *double* central null costs a fourth tap when a principal null is also required. If one permits subtracting the explicit principal main term \(X/(2\varphi(q))\), even a single shifted Riesz ramp works by the same Landau argument; that is a different filter class.

## Where the conductor factor went

The fixed half-unit margin is measured against \(\sqrt X\) at the **input** knot. In the actual large cutoff variable \(Y=AX\), the displayed inequality is the unsmoothed two-tap ramp at Y with an \(O(M\sqrt Y)\) margin. This is not a conductor-independent bound at the prime cutoff itself. The quantitative result is that, with the normalization at \(3/4\) and the fixed input margin, one can pay the conductor cost entirely in a fourth-power dilation, using two literal arithmetic taps. The original task of proving the prime-side sign is still open.
