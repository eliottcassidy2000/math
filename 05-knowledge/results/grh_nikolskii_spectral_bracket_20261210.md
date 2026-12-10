# The unrestricted GRH spectral budget lies between 28.24 and 28.64

**Proved bounds, with two exact replays.** For the normalized leading absolute budget
\[
             J(g)=\int_0^\infty y\,|\widehat g(y)|\,dy,\qquad
             \widehat g(y)=\int g(t)e^{-iyt}\,dt,
\]
over real mass-one log profiles supported on an interval of width one, the unrestricted infimum satisfies
\[
                              28.24<J_*<28.64.
\]
The upper bound is attained as a strict inequality by a concrete limiting profile from 125 positive rational grid weights and four boxes. Its corresponding algebraic differential windows retain the same zero-detection strip. This concerns the absolute critical-line budget of the window family, not an actual finite cutoff or a lower bound on a signed or otherwise cancellation-sensitive zero argument.

There is also an exact identification \(J_*=4a_2\) with the radial two-dimensional \(L^1\) Nikolskii constant. The [numerical value in Gorbachev's preprint](https://arxiv.org/html/2608.22578#S6), \(a_2\approx7.0885521451\), suggests \(J_*\approx28.35420858\). The proven interval here does not assume that computation or the preprint's new ODE formulas.

## 1. Which extremal problem this really is

Translate the profile to \([-1/2,1/2]\). Replacing it by its even part takes the real part of its transform and can only decrease \(J\), preserving mass. Now \(F(z)=\widehat g(2z)\) is even, entire of exponential type at most one, \(F(0)=1\), and
\[
                       \int_0^\infty x|F(x)|\,dx=J(g)/4.
\]
The radial lift \(F(\sqrt{z_1^2+z_2^2})\) is entire (use its even power series), is of spherical exponential type at most one, and has \(L^1(\mathbb R^2)\) norm \(2\pi J(g)/4\). Conversely average any admissible two-dimensional function with value 1 at the origin over rotations and take its real part on the real plane (using Schwarz conjugation in the entire extension), without increasing its norm. Its radial restriction has exactly the one-dimensional form above by Paley–Wiener: on the real axis it is in \(L^1\), and its inverse transform is continuous and supported on \([-1,1]\) before rescaling. Small shrinkage of the support and convolution with a mass-one smooth bump approximate its cost arbitrarily closely: the cost scales by inverse width squared, and the bump transform has modulus at most one. This gives the same infimum for smooth profiles strictly inside the interval. With \(a_2=(2\pi\mathcal C_2)^{-1}\) for the radial Nikolskii evaluation constant \(\mathcal C_2\), the equality follows. The smooth reduction and [earlier root reflection](grh_algebraic_profile_transport_root_reflection_20261210.md) also show that algebraic safe windows can approach this continuum infimum; there is no assertion that any finite grid attains it.

## 2. Lower bound from a finite signed Legendre test

Here is a direct periodization comparison, independent of the Nikolskii numerics. Take \(n=768,\ a=n+1/2\), and periodize \(F(a\theta)\operatorname{sinc}(\theta/2)\) with period \(2\pi\). It suffices to prove the bound first for a smooth compactly supported log profile by the preceding approximation. The periodization is an even trigonometric polynomial \(P(\cos\theta)\) of degree at most \(n\): the unperiodized product has type at most \(a+1/2=n+1\), and its Fourier transform is continuous and hence zero at the support endpoints. At \(\theta=0\) every noncentral copy is killed by the sinc factor, so \(P(1)=1\). Unfold, use \(|\operatorname{sinc}(\theta/2)|\le1\) and \(|\sin\theta|\le|\theta|\), and take one half of the even period:
\[
                    J(g)\ \ge\ 4a^2\int_{-1}^{1}|P(u)|\,du.
\]

The [integer replay](../../04-computation/experiments/grh_nikolskii_lower_20261210.js) specifies a sign \(s(u)\in\{-1,1\}\) by its 768 rational switch points, with positive rightmost interval. Let \(L_j\) denote the Legendre polynomials and \(m_j=\int_{-1}^1s L_j\), \(m=m_0\). Expanding \(P=\sum p_j L_j\), each \(|p_j|\le(2j+1)\|P\|_1/2\) by \(\|L_j\|_\infty=1\); also \(\sum p_j=P(1)=1\). Therefore the following approximate dual test needs **no exact root locations**:
\[
                \|P\|_1\ \ge\
                \frac{m}{1+\sum_{j=0}^n(2j+1)|m_j-m|/2}.
\]
Indeed \(\int sP=m+\sum p_j(m_j-m)\le\|P\|_1\). The switch points are specified exactly, not as error bars around putative zeros. Integrate \(L_0\) using \(u\), and \(L_j\) for \(j>0\) using \((L_{j+1}-L_{j-1})/(2j+1)\). With \(S=2^{2048}\), the fixed-point three-term recurrence has ordinate errors at most \(3^j/S\), since each error step is bounded by twice its predecessor plus its second predecessor plus \(1/S\). All switch evaluations, antiderivative truncations and sums give per-moment error at most \(8n 3^{n+1}/S\). Subtract this in the numerator and add both moment errors to every denominator difference. The replay compares the resulting rational times \(4a^2\) against \(28.24\); its lower endpoint displays as \(28.243862103\ldots\).

## 3. Upper bound from a specified algebraic window

Let \(M=128\). The [upper replay](../../04-computation/experiments/grh_deep_rational_grid_20261210.js) specifies 63 positive integers \(b_j\), \(0\le j\le62\), with sum \(10^{10}\). Form \(B(u)=10^{-10}\sum b_j T_j(u)\) in Chebyshev polynomials and \(P(z)=z^{62}B((z+z^{-1})/2)\). The grid weights of \(P\) are positive and rational. The replay verifies opposite signs on 62 disjoint rational intervals strictly inside \((-1,1)\) using the exact Chebyshev recurrence. Hence all 124 roots of \(P\) lie on the unit circle. Using four distinct positive integer exponential tilts of boxes of width \(w=\log A\) for rational \(A>1\), then applying the differential multiplier at \(3/2\), gives the algebraic windows of [the previous rational construction](grh_short_rational_grid_budget_20261210.md) with \(L=Mw\) instead of \(24w\). No root-reflection approximation is required.

Write \(a(x)=B(\cos 2x)\). Both \(\sin^4(x)\) and \(a(x)\) are \(\pi\)-periodic and invariant under \(x\mapsto\pi-x\). The limiting budget is
\[
 J=4M^2\int_0^{\pi/2}\sin^4(x)|a(x)|
      \left[x^{-3}+\sum_{k\ge1}\{(k\pi+x)^{-3}+(k\pi-x)^{-3}\}\right]dx .
\]
The replay uses the following explicit upper enclosure.
- Replace \(\pi\) in the paired denominators by a fixed-point rounding down of \(157/50\), keep \(1\le k\le24\), and extend the integration interval to \(B_0=6434/4096>\pi/2\). The inequalities \(157/50<\pi<2B_0\) follow, for example, by short alternating sums in Machin's arctangent identity. On this extended interval the omitted paired sum is at most \(1/[27(24-1)^2]\), since every denominator for \(k>24\) is at least \(3(k-1)\). Relative to \(x^{-3}\) this is at most \(1/3174\); multiply the upper enclosure of the entire partial integral by \(3175/3174\).
- For the signed partial integrand the derivative bound \(|f''|\le7000\) holds on \([0,B_0]\). Indeed \(|a|\le1,\ |a'|\le40,\ |a''|\le2300\) by its positive weights and their first two frequency moments. Write the first term as \(x\operatorname{sinc}^4(x)a(x)\), using \(|(\operatorname{sinc})^{(j)}|\le1/(j+1)\). The paired sum and its first two derivatives have absolute bounds \(1,2,4\) by comparing the plus denominator to \(3k\), the minus denominator to \((11/8)k\), and using \(\sum_{k\ge1}k^{-d}\le1+1/(d-1)\) for \(d=3,4,5\). With \(B_0<13/8\), the first-term bound is \(84+(13/8)(13/3+160+2300)\). The paired bound is at most \(16+8\cdot40+2300+4(4+40)+4\), and their sum is less than 7000.
- Use absolute endpoint trapezoids on 65,536 equal intervals, incurring at most \(7000 B_0^3/(12\cdot65536^2)\) error before the \(4M^2\) factor, by interpolating the signed integrand first. Endpoint ordinates use denominator \(2^{240}\), with sine and cosine evaluated at \(x/4\) through degrees 57 and 56 and doubled back. Each Taylor term accumulates at most \(4\cdot2^{-240}\) errors; with \(x/4<13/32\) the alternating remainder is smaller than \(2^{-240}\). Three doublings to \(2x\) give errors below \(2^{-224}\). The Chebyshev recurrence propagates these with at most \(4^j\) times \(4\cdot2^{-224}+3\cdot2^{-240}\) as an error bound at degree \(j\), by induction. Dividing by the smallest positive node (greater than \(2^{-16}\)) when computing sinc, and adding 48 reciprocal roundoffs, still gives absolute integrand error below \(2^{-65}\). The replay adds the corresponding allowance.
- Final comparison is strictly below 28.64 by integer arithmetic; the computed upper enclosure displays as \(28.623878929\ldots\).

The leading coefficient in the actual-ordinate asymptotic of [the window sign test](grh_algebraic_profile_transport_root_reflection_20261210.md) is therefore at most \(W(28.64)/\pi\) for the chosen finite family of weight \(W\). The positivity of the grid weights concerns the log density, not PSD; the Chebyshev sign changes are precisely what allows passage below the nonnegative Fourier bound \(32\).
