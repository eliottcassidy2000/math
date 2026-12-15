# The odd/odd regulator resonance has an exact leading overlap

The [shared-cutoff test](https://github.com/eliottcassidy2000/math/blob/659859033c675e66dcb75f89f65e95b886fa69c6/research/berggren-two-twist-shared-cutoff-regulator-ratio.md) leaves a possible resonant progression when the square root of the regulator ratio is rational with odd numerator and denominator. Here this progression yields an exact leading coefficient, not merely a list of candidate pairs. No rationality is claimed for any named pair of regulators.

Let D_1,D_2 be distinct soluble rank-one twists, with generator heights R_i, and suppose sqrt(R_1/R_2)=A/B in lowest terms with A,B odd. Let U_i(x) count genuine parents waiting for their mate at logarithmic numerator cutoff x, as in the [single-twist window law](https://github.com/eliottcassidy2000/math/blob/bb420dd3883a26980b45afa4dc0a0127cedd878e/research/berggren-rank-one-full-parity-delay-autocorrelation.md). For each fixed h,
```
integral_0^T U_1(x)U_2(x+h) dx
   = sqrt(T)/(B sqrt(2R_1)) · K(h) + o(sqrt(T)).
```
Here K is the mean of the intersections of the two windows in a resonant shell, as defined below. It is nonnegative, continuous, Lipschitz and compactly supported, and its integral over all h is strictly positive. In particular there is an open interval of genuine order-sqrt(T) correlations. This does not imply positivity at lag zero or that the arithmetic resonance assumption holds.

## The signed height correction is an actual local function

Write t=m/n>1 with primitive integers m,n>0. On each torsor let Phi(P)=[P−iota P] in E_D. The rational function x(Phi(P)) is invariant under iota and descends to a degree-four morphism F_D of the t-line: Phi has degree four, the elliptic x map degree two, and the t map degree two. Pick an integral homogeneous lift F for it. Let G be a homogeneous integral lift of the degree-four Lattès map x(Q)↦x(2Q) on E_D. For each place v and a nonzero homogeneous vector w define
```
g_v(w)= log ||w||_v
     + sum_{i≥0} 4^(−i−1) ψ_v(G^i(w)),
ψ_v(w)=log||G(w)||_v−4 log||w||_v,
C_v([w])=g_v(F(w))−4 log||w||_v.
```
Use maximum norms. The terms ψ are continuous bounded projective functions (the two output forms have no common projective zero), so the series converges uniformly after subtracting log||w||. Thus C_v is continuous projectively. Outside a finite set of places both homogeneous pairs have unit resultant and C_v=0: primitive inputs remain primitive there. Scalar changes in the lifts cancel in the sum by the product formula. Global telescoping and the definition of the canonical height give
```
2 hat h(Phi(P)) = 4 h(t) + sum_v C_v(t).
```
Indeed the left side is the limit of 4^(−i) h(x(2^i Phi(P))). On t>1, h(t)=log m. Hence the window relative to its shell center R_i k²/2 is exactly
```
[ −(sum C_v(t))/4, −(sum C_v(t))/4 + log(1+1/t) ).
```
Assign the empty window to a nongenuine parent. In contrast with a bounded-error canonical-height comparison, this formula gives the offset itself. The finite prime corrections must stay on the *same joint progression* as their parents.

## Compute the limiting coefficient on the resonant progression

By the [odd witness index law](https://github.com/eliottcassidy2000/math/blob/275b1978e4ac726307db8b3adb0c5c3af52d1441/research/berggren-fixed-twist-exact-height-count-odd-witness-coset.md), with a rational origin and iota(P)=A_i−P, the four parameters on positive odd shell k come from
```
P=(k+a_i)/2 · G_i + T_i,   T_i in E_i[2],
```
where a_i is the generator coefficient of A_i. Quotienting by the cover involution pairs positive and negative witnesses; counting only positive k counts each parameter once. The regulator-ratio test proves that all but finitely many contributing shell pairs have k=Bj,l=Aj with j positive odd. On j=2n+1 the two point lists translate by (B G_1,A G_2) at each n, on the real and finitely many local groups simultaneously.

Separate n into parity classes to fix the real connected components. On each class let H_fin be the compact closure of the cyclic translation in the product of the finite-place groups of the two twists; it is profinite. Retain its actual starting coset, which can differ between parity classes. The joint real motion has Haar measure on the two-circle torus by [quadratic character isolation and independence of the angles](https://github.com/eliottcassidy2000/math/blob/364a232d10585b5cead3b6616528958cebad8e21/research/gauss-berggren-twist-shell-joint-independence.md). Crucially the real pair is independent of that *joint* finite phase: every finite quotient of H_fin gives just residue classes of the common n, and every such progression remains equidistributed on the real torus by the same irrationality. Approximate continuous finite-place functions by locally constant ones on these quotients. This does not separate the two twists' finite phases from one another.

For a sampled joint position, form the two sets of at most two relative waiting windows by the preceding formula and sum |I∩(J−h)| over their ordered cross-twist pairs. Let K(h) be its expectation in the Haar product just described, averaged over the two parity classes. This function of joint position is bounded, with possible discontinuities only at finitely many real slopes separating the genuine chamber from its complement. Those sets have real Haar measure zero. Equidistribution therefore gives precisely this expectation as the average over resonant j. All windows live in bounded offsets, so truncation at 0,T costs O(1); only boundedly many shells can touch either endpoint since consecutive squared heights separate. The number of positive odd j with (R_1 B²/2)j²≤T is sqrt(T)/(B sqrt(2R_1))+O(1), proving the asymptotic.

For each pair of windows, overlap length is Lipschitz in h with constant at most one; all offsets are bounded and each shell has at most two genuine parents. These facts give uniform support and a uniform Lipschitz constant for K. Finally integrating over h yields the expectation of the product of the two total waiting lengths, by the interval-convolution identity. On any accessible real component each twist has a genuine window on a set of positive measure (indeed the rank-one chamber law has one or two genuine parents off its walls). Those real measures factor after conditioning on any finite phase, and lengths are strictly positive inside the chamber. Hence the integral of K is positive.

Archive transfers: [fixed prime-array selector](https://github.com/eliottcassidy2000/math/blob/747ecd82c206b8c781bf768beeaeb92526374e9f/research/gilbreath-single-column-selector-early-straight-and-bent-tolls.md) keeps a marked origin rather than aligning two independently good lanes; [simultaneous Witt norms](https://github.com/eliottcassidy2000/math/blob/ad4b13e4d8ba923c86895203cf8a43a0fe467cce/research/witt-scalar-multiple-subfield-norms-divisor-profile.md) retain a shared finite constraint instead of multiplying marginal counts; [the three-way Sierpiński overlap](https://github.com/eliottcassidy2000/math/blob/331c8c5d66ab292730e7bff2502496bb90bceda6/research/rule90-triple-overlap-triangular-resonance.md) supplies a distinct example where the joint overlap is not determined by pair calibrations.
