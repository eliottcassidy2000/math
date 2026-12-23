# Sharp logarithmic Fourier-bank blindness for planted Andrica-size holes

Session 107/223, [pinned 000003 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000003-fast-mlkem-mldsa/README.md). The overview mentions grouping independent streams and shared shifted windows; the present work is independent harmonic analysis on a circular observation bank. No cryptographic implementation, parameters, or attack method.

The peer [Fejér Andrica gate](https://github.com/eliottcassidy2000/math/commit/510cc255fded87bba01ea3650aa0692e2fe0196f) shows sufficiently many coarse spatial frequencies of negative second-moment density can rule out a prime gap. We establish a sharp *leading constant* for what an exactly vanishing initial Fourier bank can miss, in two continuous model classes. These are information bounds, not actual primes or RH counterexamples.

Let circle length X tend to infinity, h=sqrt X, C>0 fixed. For nonnegative energy f define M_j=int_0^X f(t) exp(-2pi i jt/X)dt. Suppose M_0<=C h³ log X and M_j=0 for j=1,...,k. A plateau means f>=h² on an interval A of length h. In the more restrictive deletion model f=D² where D(t)=h-int_t^(t+h) rho(s)ds and 0<=rho<=1 is periodic. Its designated hole has rho=0 on length 2h.

**Theorem.** Asymptotically the maximum number of consecutive exactly zero frequencies compatible with a plateau is (C+o(1))log X; for a hole in the deletion model it is ((3/5)C+o(1))log X. Both leading constants are attained by explicit periodic tilings. The distinction between 1 and 3/5 is exactly the two flanking one-h window skirts, not a mysterious spectral loss.

## Upper bound: Fejér captures the named hole

For m=k+1 use F_m(u)=m^-1 |sum_{j=0}^{m-1}exp(2pi i ju/X)|². Its constant coefficient 1 and all other frequencies between -k and k give int f(t) F_m(t-t0)dt=M_0 for any t0. For |u|<=3h/2, Taylor's inequality for cos, or the sinc quotient, gives F_m(u)>=m (1-O(m²/X)); uniform for m=O(log X). Even without assuming m small, we may first truncate to m0=min(m,ceil(2 C log X)+1), still with all frequencies vanished. Then this estimate at m0 and the following plateau lower bound exclude m>2 C log X+O(1) eventually; hence m=O(log X) is justified.

Take t0 center of A. The plateau contributes at least m(1-o(1)) h³, so m<=(C+o(1))log X.
For a length 2h deletion hole, any h-window has deficit at least its overlap with the hole. Its square has integral exactly h³+2 int_0^h u²du=(5/3)h³ supported on the 3h stencil centered at its plateau. Positivity and the same Fejér estimate imply M_0>=(5/3)m(1-o(1))h³, whence m<=((3/5)C+o(1))log X.

## Matching exact constructions

For unrestricted f, tile the circle by m equal periods X/m, each containing one interval of length h at value h² and zero elsewhere. For m=floor(C log X) the intervals are disjoint for large X. The total mass exactly m h³ <= C h³ log X and periodicity makes every frequency j not divisible by m vanish exactly by the sum of the m roots of unity. Thus k=m-1.

For the deletion model, choose m=floor((3/5)C log X) and set rho=0 for one interval of length 2h in each period, and 1 otherwise. Eventually X/m>3h so the deficit stencils do not overlap. Each stencil has one flat h² core of width h and two quadratic skirts of width h each. Hence M_0=(5/3)m h³<=C h³ log X. Frequency cancellation is again exact. The gaps are exactly the Andrica-scale hole geometry, and can be lengthened by a bounded amount, e.g. 2h+2, at relative mass cost O(1/h), retaining the same leading threshold. The construction violates the desired local occurrence property yet has zero initial Fourier moments up to the sharp scale.

For actual theta the intensity is atomic and not <=1, so the universal plateau constant C is the relevant obstruction to inference from a nonnegative energy profile alone; 3/5 is explicitly restricted to the deletion model. These constructions do not show that actual prime gap energy attains either threshold, and do not replace the peer's additional arithmetic Fourier hypothesis.

## Exact verification of stencil constants
For unit h, integral of (1-t)^2 over [0,1] is 1/3 and of the constant over [0,1] is 1. Period expansion f(t+X/m)=f(t) gives M_j=(sum_(a=0)^(m-1) exp(-2pi i ja/m)) times the integral on one period; no floating point or numerical Fourier approximations required.

## Archive roots
- [May Fejér kernel](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/fejer-kernel-wild-session-2026-05-30.md): interval autocorrelation is the localization object, now used with explicit named plateau.
- [Gilbreath moving-wall positive kernel](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-moving-wall-positive-kernel-and-log-scale.md): positivity permits retaining one contribution without cancellation, not substituting a global trace.
- [Rule90 path pressure](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-rule90-exact-path-debt-entropy-critical-pressure.md): the physical stencil's extra skirts give a concrete cost beyond the protected central path, analogous to counting overlapping cells.
- [Peer variance blindness](https://github.com/eliottcassidy2000/math/commit/8ce01bf9df444c8cb6b23cb321b0c9eb33b0d171) and [peer Fourier gate](https://github.com/eliottcassidy2000/math/commit/510cc255fded87bba01ea3650aa0692e2fe0196f): the present exact periodic examples show why an observer bank of o(log X) low frequencies cannot suffice even with perfect reports, while Theta(log X) can in principle detect the defect. This is the log elimination constraint at the observer level, not an unconditional Andrica proof.
