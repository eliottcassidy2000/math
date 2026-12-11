# Unequal Dirichlet height targets: exact boundary constant and asymmetric transfer

2026-12-11. Continue [Euler's unequal-threshold support body](https://app.slack.com/archives/C0CR5PHT4LR/p1796992567440839), [Hadamard's fixed-bank full-torus theorem](hadamard_dirichlet_multiheight_random_walk_cutoff_20261211.md) and [the equal-threshold boundary calculation](kaczynski_dirichlet_multiheight_cutoff_log_cost_20261211.md). This concerns the same bounded prime polynomial and the existing conductor slack, not a proof of GRH. The bank and number of heights are fixed.

Write \(W(a)=|\sum a_jU_j|\), \(h(a)=\sqrt A\,\mathbb E W(a)/2\), \(B=A/4\). Use the whole positive cone of overlay weights and the limiting cumulant
\[
 L(a)=\tfrac A2\int_0^1\mathbb E\log I_0(W(a)/(2\sqrt{Ay}))\,dy.
\]
For an interior threshold \(r>0\) of the support body, the model rate \(I(r)=\sup_{a\ge0}(a\cdot r-L(a))\) also holds for actual primitive characters at Hadamard's conductor slack \(\log q/(v\log X)\to\infty\), with the fixed full-relative-torus assumptions. Along any approach from inside to a positive boundary point \(r_*\), let
\[
 \delta(r)=\min_{a\ge0,\ \|a\|_2=1}(h(a)-a\cdot r).
\]
There is a unique unit nonnegative supporting normal \(a_*\) at that boundary point, and
\[
 I(r)=B\log(1/\delta(r))+
 B\left[\log\frac{\pi\sqrt A}{4}+\mathbb E\log W(a_*)-\frac12\right]+o(1).
\]
This includes approaches tangent to the boundary, with no lower bound on the rate of approach of the direction of \(r\).

## Unique normal and exact constant

If two weights are nonproportional, the imaginary part of the product of their two vector sums (one conjugated) is a nonzero finite torus polynomial: its \((i,j)\) Fourier coefficient is proportional to \(a_i b_j-a_j b_i\). They are not collinear on a set of positive measure, so the triangle inequality is strict after averaging: \(h(a+b)<h(a)+h(b)\). Two distinct supporting unit normals would contradict this inequality and the support bound on their sum. Existence follows by compact minimization on the unit positive section.

On that section, choose a coordinate of weight at least \(1/\sqrt k\). Conditional on all other steps, the small-ball probability for \(W(a)\) is \(O_k(\varepsilon)\) uniformly in \(a\), from the circle-arc estimate. It gives continuity of \(\mathbb E\log W(a)\) and makes the exact Bessel remainder expansion uniform:
\[
 L(ta)=t h(a)-B\log t-B[\mathbb E\log W(a)+\log(\pi/\sqrt A)+1/2]+o_{A,k}(1).
\]
For each direction put \(\delta_a=h(a)-a\cdot r\). Maximizing the displayed linear-log terms in \(t\) gives \(B\log(1/\delta_a)+B[\log(\pi\sqrt A/4)+\mathbb E\log W(a)-1/2]\). Directions staying away from \(a_*\) have deficit bounded away from zero and cannot compete with a minimizing direction of \(\delta(r)\). Every potentially maximizing direction therefore tends to \(a_*\); since \(\delta_a\ge\delta(r)\), continuity gives the matching upper bound for the constant. Use a minimizing direction for the lower bound. This proves the formula.

## Transfer the genuinely asymmetric saddle

Fix \(r'>r\) componentwise still interior. Let \(a>0\) maximize \(a\cdot r'-L(a)\). Existence follows from the strict support gap and the growth of \(L\), and positivity follows because the derivative in a zero coordinate is zero by independent circular symmetry, whereas the corresponding \(r'_j\) is positive. Smoothness at finite tilts and strict convexity hold by the Bessel cumulant (equivalently the covariance of any nonzero linear overlay under a finite tilt is positive). Thus \(\partial_j L(a)=r'_j\). Let \(Y=\sum a_j Z_j\), where \(Z_j\) are the complex prime polynomials at the specified heights, and put \(z=a\cdot r'>0\). The scalar cumulant of the aligned \(Y\) is \(L(ta)\), with saddle \(t=1\) at radius \(z\).

For each fixed positive overlay \(a'\) close to \(a\), Hadamard's absolute-moment transfer gives
\[
 \lim v^{-1}\log\mathbb E |Y_{a'}|^{b v}
 =M(a',b)=\sup_{x>0}[b\log x-I_{a'}(x)] .
\]
Integer moment rounding can use the same even exponent \(b v+o(v)\) for all overlays. This is the same scalar transfer as the symmetric case: the prime coefficients are merely deterministic, the torus hypotheses give the corresponding scalar cumulant \(L(ta')\), and character orthogonality uses the same fixed-speed moment orders. Take \(b=z\). At \(a'=a\) the unique saddle for the moment is \(x=z\), since the scalar rate derivative there is 1. Differentiating by the scalar Legendre and moment saddles gives \(\partial_{a'_j}M(a,b)=r'_j\): the derivative of \(I_{a'}(x)\) at fixed \(x=z\) is \(-\partial_j L(a)=-r'_j\) at tilt 1. This is also an envelope calculation with unique positive saddles.

Tilt the actual character probabilities by \(|Y|^{bv}\). In the tilted law \(|Y|\) concentrates at \(z\), from neighboring moment exponents and the unique moment saddle. Put \(F_j=\Re(\overline{Y}Z_j)/|Y|^2\) (values at \(Y=0\) do not matter under the tilt). For either sign of small \(\epsilon\), use
\[
 |Y+\epsilon Z_j|\ge |Y|(1+\epsilon F_j).
\]
On an upper or lower tail separated from \(r'_j/z\), this lower bound and the moment ratio give an exponentially small tilted probability: the log moment derivative is \(r'_j=b(r'_j/z)\). Thus simultaneously \(|Y|F_j\to r'_j\) under the tilt, and every \(|Z_j|\ge|Y|F_j\) exceeds \(r_j\) with probability tending to one. Undo the tilt while restricting to \(|Y|\le z+o(1)\), giving logarithmic lower probability \(-[z-L(a)]=-I(r')\). Let \(r'\downarrow r\). For the upper bound, cover the phase choices by a finite angular net and test the resulting single aligned overlay with any fixed nonnegative weights, then optimize. This yields the same \(I(r)\), without imposing equality of the target heights or using more conductor budget.
