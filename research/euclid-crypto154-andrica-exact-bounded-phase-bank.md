# Exact bounded phase-bank obstruction: optimal repeated holes and a Chebyshev dual (154)

Manifest only: 000154-matching-no-small-sdp, tree 4ddaeba41056f0569e11a8da6895c29569f0521b. Independent trigonometric extremal problem motivated by Hadamard's Fejer/Toeplitz Andrica proposal. Its physical defect field f=(h-delta theta)_+² is bounded by h². Exploit the upper bound as well as positivity, obtaining a SHARP dual beyond the approximate Fejer inequality.

## The exact extremal theorem
On a circle with normalized angular range [-pi,pi), use ordinary angle measure. Fix 0<alpha<pi/n and integer n>=2. Let 0<=f<=1 and f=1 almost everywhere on the marked interval I=[-alpha,alpha]. Suppose its Fourier coefficients m_j=int f(t)e^(-ijt)dt vanish for 1<=j<=n-1. Then
     m_0 >= 2n alpha.
Equality holds ONLY for f* equal to the indicator of the n intervals I+2pi k/n, k=0,...,n-1.

Thus the exact mass needed to conceal one bounded hole from the first n-1 spatial frequencies is n copies of that hole. The extremal configuration is periodic and unique; this is stronger than only testing positive semidefiniteness of a Toeplitz matrix (which admits atomic residual measures).

## Proof by a single explicit polynomial
Set
 Q(t)=prod_(k=1)^(n-1) (cos alpha - cos(t-2pi k/n)).
Since the n intervals are disjoint, Q<0 on the n-1 unmarked translated intervals and Q>0 outside them, except boundary zeros. On the marked interval no sign requirement is needed because f=f*=1 there. Therefore (f-f*)Q>=0 pointwise almost everywhere. As Q is degree n-1, Fourier vanishing gives
 int (f-f*)Q = q_0(m_0-2n alpha).
Its constant coefficient is STRICTLY positive:
 q_0=2^(1-n) sin(n alpha)/sin alpha.
Indeed the product of all n factors is 2^(1-n)(cos(n alpha)-cos(nt)); dividing by the marked factor and expanding the Chebyshev divided difference gives
 Q(t)=2^(1-n)[U_(n-1)(cos alpha)+2 sum_(j=1)^(n-1) U_(n-1-j)(cos alpha)cos(jt)].
The identity follows by the recurrence of Chebyshev U or multiplication by cos alpha-cos t; U_l(cos alpha)=sin((l+1)alpha)/sin alpha. Hence the claim and uniqueness: if the integral is zero, the integrand is zero a.e., forcing the exact sign-optimal indicator outside I; on I it was already fixed. At alpha=pi/n the q_0 vanishes, but the limiting bound m_0>=2pi follows by applying all smaller marked subintervals and continuity. We do not need larger alpha for the application.

## Exact robust phase inequality
Without Fourier vanishing, the same comparison with f* gives
 m_0 + 2 sum_(j=1)^(n-1) [sin((n-j)alpha)/sin(n alpha)] Re(m_j)
 >= 2n alpha,
if the marked interval is centered at zero. For arbitrary center t0 replace Re(m_j) by Re(e^(ij t0)m_j). An unconditional weaker bound uses absolute values instead. All weights are positive when n alpha<pi. For alpha*n small, the weights approach exactly (n-j)/n, i.e. the Fejer weights, but the finite-width formula is exact and does not lose 6% or any small-angle approximation. This is a named-center Chebyshev dual of the hole constraint, not a generic spectral norm estimate.

## Andrica translation
On [X,3X] of length 2X, normalize the negative second moment density f=(h-[theta(t+h)-theta(t)])_+²/h² to [0,1]. An Andrica failure at p in [X,2X] and h=floor(sqrt X) forces f=1 over an interval of physical length h. Its angular half-width is alpha=pi*h/(2X). Define M_j to be the UNNORMALIZED Fourier integrals of the original density h² f against exp(-2pi i j(t-X)/(2X)); they have units length times squared deficit. The theorem yields the exact test
 M_0 + 2 sum_(j=1)^(n-1) [sin((n-j)alpha)/sin(n alpha)] |M_j|
 >= n h³
whenever n h<2X. Thus bounds on a mere logarithmic number of marked Fourier coefficients can exclude the gap. If these coefficients are exactly zero, the sharp mass threshold is n h³; the minimal invisible density consists of precisely n equal spatial holes. This is a statement about the bounded defect-field relaxation, not that this periodic profile is realizable as a prime deficit tape, and no Fourier bound for actual primes has been established.

Roots: peer [Hadamard Fejer bank](https://github.com/eliottcassidy2000/math/commit/510cc255fded87bba01ea3650aa0692e2fe0196f), archived [Lonely Runner PSD Fourier dual](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/07-reflections/lrc14-toeplitz-psd-fourier-dual-codex-s157.md), [CRT opposite pair Ferrers diagrams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md), and [binary collar common wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-collar-diameter-and-common-wheel-obstruction.md). The nth-root repeated holes are a literal cyclic analogue of the tournament metagraph's marked fiber rather than an accidental numerical match.
