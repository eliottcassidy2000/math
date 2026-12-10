# The outer edge of Mellin-filter zeros and a rational parity effect

December 10, 2026. [The first collision cell](https://github.com/eliottcassidy2000/math/commit/c1461dcb54bf1706f808001b7e907dafbf70d6df) and [the phase-quartic ray](https://github.com/eliottcassidy2000/math/commit/dcb59a383626b092310d4faf9fa025c9fde38689) ask how far up the line one first finds an off-line zero. Here we find how far a zero can move **away from** the line, with no height cutoff. These are filter zeros, not L-function zeros.

## Exact envelope

Let $G(w)=c+\sum_{j=1}^r a_j\cos(u_jw)$, with positive masses, $0<u_1<\cdots<u_r=v$, and $b=a_r$. In the Mellin convention $G(w)=F(iw)$, the distance from the line is $|\Im w|$.

- If $b\ge c+\sum_{j<r}a_j$, every zero is real for every frequency vector.
- Otherwise let $Y_*>0$ be the unique solution of $b\cosh(vY_*)=c+\sum_{j<r}a_j\cosh(u_jY_*)$. No zero has $|\Im w|>Y_*$. For frequencies linearly independent over the rationals, the bound is sharp as a supremum.
- A zero at $\Im w=Y_*$ requires and is implied by $u_j\Re w=0\bmod 2\pi$ for every $j<r$ and $v\Re w=\pi\bmod 2\pi$.

Proof. At fixed $y>0$, divide real and imaginary coordinates by $\cosh(vy)$ and $\sinh(vy)$, respectively. The outer cosine traces the unit circle. Each inner cosine traces an ellipse whose longer semiaxis is $\cosh(u_jy)/\cosh(vy)$; the other semiaxis is strictly smaller. The constant adds $c/\cosh(vy)$ along the positive real axis. The triangle inequality gives the bound, with equality exactly at the asserted phases. This uses the strict positivity of $c$. Each normalized ratio is strictly decreasing for $y>0$ by logarithmic differentiation and tends to zero. This proves existence and uniqueness and handles the all-real case including equality at $y=0$.

For rationally independent frequencies, approximate the phase vector $(0,\ldots,0,\pi)$ by real translates using Kronecker's torus density theorem. On compact sets the translated functions converge to the phase-aligned sum with the outer term negated. That sum has a simple zero at $iY_*$ by the strict decrease of the normalized ratio, so Hurwitz gives original zeros with imaginary parts approaching $Y_*$. This is the usual almost-periodic viewpoint (cf. [Jessen and Tornehave](https://doi.org/10.1007/BF02392225)); the bound here comes directly from the paired cosine ellipses.

For a commensurate packet with integer frequencies $j$ times a lattice step, let $J$ be its outer index and $d$ the gcd of its positive inner indices. If there is at least one inner index, exact attainment requires and is equivalent to $d/\gcd(d,J)$ being even: the inner phases vanish exactly at multiples of $2\pi/d$ in step units. Thus a nonzero first inner index of 1 precludes exact attainment, no matter how many other coefficients are added. This applies to positive reciprocal lattice packets in the strict regime, not as an improvement to their minimum log-span certificates.

## Odd-denominator loss for five atoms

Write $u=u_1$, $a=a_1$, and $k=v/u=p/q$ in lowest terms. For even $q$ the maximal displacement equals $Y_*$. For odd $q\to\infty$, in any fixed compact subset of the strict regime $b<c+a$ with positive masses and $0<u<v$, it equals $Y_*-K\pi^2/q^2+O(q^{-4})$ uniformly. At $Y_*$ set

$$
\ell=\frac{a\sinh(uY_*)}{b\sinh(vY_*)},\qquad
D=bv\sinh(vY_*)-au\sinh(uY_*),\qquad
K=\frac{a\cosh(uY_*)-b\cosh(vY_*)\ell^2}{2D(k-\ell)^2}>0.
$$

For the proof, give the inner and outer real phases offsets $\alpha$ and $\beta$ from 0 and $\pi$. Near alignment $\beta=k\alpha+\delta$, where the allowed small offsets are $\delta=2\pi(pn/q-j-1/2)$ for integers $n,j$. In $c+a\cos(\alpha+iuy)-b\cos(\beta+ivy)=0$, the linearized imaginary part vanishes at $\beta=\ell\alpha$ and the real derivative in $y$ is $-D<0$. Since $\ell<1<k$, the two-variable implicit function theorem in $\alpha,y$ applies. In the real equation, the quadratic phase correction is $[-a\cosh(uY_*)\alpha^2+b\cosh(vY_*)\beta^2]/2$. Substitution gives $y=Y_*-K\delta^2+O(\delta^4)$, with no odd term because reversing $\delta$ negates both phases and leaves $y$ fixed. Positivity of $K$ follows from $\ell<a\cosh(uY_*)/[b\cosh(vY_*)]<1$. The analytic branch is strictly decreasing in $|\delta|$ near zero. There is a uniform gap below $Y_*$ outside a fixed neighborhood of alignment, by compactness and the equality test. For large $q$ the closest available offset already exceeds that gap, so it gives the global maximum. That offset has magnitude 0 for even $q$ and $\pi/q$ for odd $q$. Small odd $q$ need not leak at all.

At uniform masses $(c,a,b)=(1,2,2)$, $u=1,v=2$, the formal envelope is $\operatorname{arcosh}((1+\sqrt{13})/4)=0.543535\ldots$; the harmonic packet itself has all zeros on the line. Detunings with denominators tending to infinity, or irrational detunings, have supremal displacement tending to this positive number. Thus leakage can go to infinite height without its farthest displacement tending to zero. For a numerical check, at $v/u=2+1/101$, the envelope is $0.54012198\ldots$ and the nearest-phase equations give $0.54004297\ldots$.

## Archive transfers and limitations

- [Walsh–Legendre alignment in Paley tournaments](https://github.com/eliottcassidy2000/math/commit/b84b69faa593534bbd09fb0972548c456fc320ff) suggested distinguishing the jointly available phases from per-coordinate maxima.
- [Forbidden tournament path-count residues and the five-cycle bridge](https://github.com/eliottcassidy2000/math/commit/003d961d87e7aae66c8743556b72e92b6e850640) suggested testing for an absent exact residue before choosing a perturbative nearest one.
- [Chess retrograde boundary-only audit](https://github.com/eliottcassidy2000/math/commit/ede17f19af8e02ba27da1478667e48dab57d88a3) suggested checking the boundary equality cases before promoting a local estimate to a global optimum.
- In the tame equal-character counterexample, joint lift compatibility also matters despite agreement of marginal data. No Habiro consequence follows here. The finite rational-square shortlist controls common zeros of two transforms, not the individual zeros estimated here. The conductor-five one-sign gate already has a nonvanishing multiplier on its detection strip; this does not give the prime inequality.
