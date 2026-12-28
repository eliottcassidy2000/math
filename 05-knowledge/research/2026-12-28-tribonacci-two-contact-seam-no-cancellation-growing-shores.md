# Two positive contacts cannot cancel the dominant Tribonacci branch, at any shore length

2026-12-28. Restricted interval-tiling cycle packing polynomial (not arbitrary tournament packings):
\[
\sum_{n\ge0}F_n(x)z^n=\frac{1-z^2}{1-z-z^2+(1-x)z^3}.
\]
For left/right shore lengths l,m≥2 with independent positive activities α,β on the two overlapping length-three tiles crossing their boundary, the exact seam polynomial is
\[
P_{l,m}=F_l F_m+x(\alpha F_{l-2}F_{m-1}+\beta F_{l-1}F_{m-2}).
\]
The following proves the noncancellation requested for the longer left shore, and a stronger two-growing-shores density statement. It does not assert finite real-rootedness for every marked polynomial.

## The phase fence

For x<0 set x=1−r(r²+r−1) with r>1. The three distinct recurrence roots are −r and λ=s e^{iθ}, conjugate λ, with s²=r²+r−1, cosθ=(r+1)/(2s), 0<θ<π/3. Partial fractions give
\[
F_j=c_0(-r)^j+c\lambda^j+\bar c\bar\lambda^j,\qquad
c(\lambda)=\frac{\lambda+1}{3\lambda+1},\quad c_0=\frac{r-1}{3r-1}.
\]
In particular 2 Re c=1−c_0. Write c=|c|e^{iφ}. The normalized oscillation is
\[
F_j/(2|c|s^j)=\cos(jθ+φ)+e_j,\quad
|e_j|\le\frac{r-1}{2r}(r/s)^j<\sin(θ/2).
\]
The strict inequality uses s>r so sin²(θ/2)>(r−1)/(4r), and (r−1)/r<1.

**No consecutive zeros and no alternating nonzero triple.** If F_j=F_(j+1)=0, both phase angles lie within arcsin δ<θ/2 of some zero of cosine, where δ=(r−1)/(2r). They are separated by θ<π/3: neither the same cosine zero nor two different ones can fit. For an alternating triple, after possibly reversing all signs, both endpoints would be positive and the middle negative. Put t=(j+1)θ+φ (add π if signs reversed). Then cos(t±θ)>−δ and cos(t)<δ. But with a=cos t,
\[
\min(\cos(t-\theta),\cos(t+\theta))
=a\cos\theta-\sqrt{1-a^2}\sin\theta.
\]
This is convex on [-1,δ], so its maximum is at −1 or δ. The first gives −cosθ<−δ; the second gives <−δ by δ<sin(θ/2). Contradiction. All inequalities are uniform in the discrete index j; no asymptotic assumption on the left shore has been used.

## Exact fixed-left-shore noncancellation

In the dominant λ term on the right, the seam factor is
\[
A_l(\theta)=F_l+x(\alpha F_{l-2}\lambda^{-1}+\beta F_{l-1}\lambda^{-2}).
\]
If A_l vanished, its imaginary part would force
\[
\alpha F_{l-2}=-\frac{2\cos\theta}{s}\beta F_{l-1}.
\]
Neither F_(l−2) nor F_(l−1) can be zero because consecutive zeros are impossible. Substitution in the real part gives
\[
F_l=\frac{x\beta}{s^2} F_{l-1}.
\]
Since α,β>0 and x<0 these two equations require the alternating sign triple F_(l−2),F_(l−1),F_l. The phase fence excludes it for every l≥2. Thus a fixed arbitrary left shore retains the dominant conjugate pair on the entire negative real branch.

For fixed l and compact angular interval inside (0,π/3), the residual real-root term is exponentially smaller as m→∞. The nonvanishing factor has a smooth continuous argument on the interval, giving sign samples at mθ+arg(c A_l)=jπ; at least m(interval length)/π−O(1) distinct negative real roots result. The degree bound floor((l+m)/3) implies the uniform angular limiting density.

## Stronger: both shores grow, no size ratio restriction

For θ in a fixed compact J⊂(0,π/3), set κ=x/s³<0 and the traveling-wave factors
\[
U=1+\kappa(\alpha+\beta)e^{-3i\theta},\quad
V=1+\kappa(\alpha e^{-i\theta}+\beta e^{i\theta}).
\]
The leading expansion with both l,m large is
\[
\frac{P_{l,m}}{2|c|^2s^{l+m}}
=\operatorname{Re}(Ue^{i((l+m)\theta+2\phi)})
+\operatorname{Re}(Ve^{i(l-m)\theta})+o(1).
\]
The exact choice of V follows by multiplying λ^l with conjugate λ^m. The remainder is uniformly O_J((r/s)^min(l,m)), with coefficients bounded for fixed positive α,β. Its sign is not needed.

The primary traveling wave is strictly dominant over the reflected wave:
\[
|U|^2-|V|^2
= -8\kappa(\alpha+\beta)\cos\theta\sin^2\theta
 +4\kappa^2\alpha\beta\sin^2\theta>0.
\]
Consequently |U|−|V| has a positive lower bound on J; U has a smooth argument there. At each point satisfying (l+m)θ+2φ+arg U=jπ, the main wave is ±|U| and dominates both the reflected wave and the remainder, regardless of l/m. For l+m large the phase is strictly increasing there because only the first term has a growing derivative. Between consecutive samples there is a distinct real root. Thus for min(l,m)→∞ there are at least (l+m)|J|/π−O(1) real roots on J. The degree is at most floor((l+m)/3): every term represents disjoint size-three tiles, including at most one seam tile. Cover the full angular range by compact intervals to obtain the uniform angular density and at most o(l+m) roots off the negative branch. The same asymptotic density holds along any sequence l+m→∞ with l,m≥2: pass to either a fixed-shore subsequence or a subsequence with both growing, using the established fixed-shore theorem (swap left/right and α/β if needed).

The remarkable feature is the positive difference of squares. A two-contact overlap preserves a strict dominant wave even when both shores have macroscopic length; this does not follow from fixed-left-shore noncancellation alone.

## Edge scaling changes when both shores grow

Near θ=0, x=−2θ²+O(θ⁴), c→1/2, c0→0, s=1+O(θ²), r=1+O(θ²). Let N=l+m and l/N→p∈[0,1]. On compact real or complex u intervals, substitute θ=u/N via the analytic local even branch of r(θ); the preceding explicit expressions give
\[
P_{l,m}(x(u/N))\longrightarrow\cos(pu)\cos((1-p)u).
\]
Indeed each shore factor has its own limiting cosine and the seam terms carry x=O(N^-2), hence disappear at leading edge scale. The fixed-shore limit is the special case p=0 or 1. For p≠1/2 the first positive limiting zero u=π/(2 max(p,1−p)) is simple; a corresponding real root exists with
\[
x\sim-\frac{\pi^2}{2N^2\max(p,1-p)^2}.
\]
When p=1/2 the first limiting zero is double. This calculation does not resolve its finite splitting; the global density result remains valid without that resolution.

## Structural ties

The [Tribonacci interval/claw construction](https://github.com/eliottcassidy2000/math/blob/main/03-artifacts/drafts/tribonacci-web-research.md) underlies the recurrence. The [Lucas transfer resonance](https://github.com/eliottcassidy2000/math/commit/1e9ddd9d69d408570f70cb350a41615e231bf5f3) suggests retaining the actual conjugate wave amplitude. [Named overlap residual](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L53937-L53942) motivates comparing both wave coefficients rather than only the degree. Here strict positivity is an explicit imaginary-part and squared-modulus certificate, not an extrapolation of finite root data.
