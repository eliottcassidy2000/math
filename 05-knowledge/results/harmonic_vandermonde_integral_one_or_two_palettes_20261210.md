# Exactly one or two palettes suffice for the primitive simplex stencil

December 10, 2026. [Euler's \(K_5\) refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796874599207689) attains the whole factorial Smith divisor in one repeated-level pattern. The phenomenon has a sharp classification and, even where it fails, **two** palettes always suffice. This is about the anchored diagonal first-derivative stencil, not about all possible mixed-root readouts or the unrestricted global pattern count.

Use the notation of the [factorial Smith decoder](harmonic_minimal_palette_vandermonde_integral_factorial_decoder_20261210.md): \(r=\ell+2\) variables per Vandermonde minor, \(m=r-1\) distinct integer levels in the added palette, and exact common divisor
\[
 D_r=\frac{\prod_{j=0}^{m}j!}{\operatorname{lcm}(1,\ldots,m)}.
\]
Fix an anchor \(a\), a set \(U\) of \(m-1\) significant types, and give all types outside \(U\) the repeated level. The question is how many such palettes on this same \(U\) are required to attain \(D_r\) rather than a proper multiple on every coefficient indexed by \(U\cup\{i\}\).

For the first-blind layers with \(\ell\ge3\), the answer is **one if \(r=5\) or \(r=7\)**, and **two otherwise**. The corresponding first contact arities are 10 and 21. The two palettes can be chosen uniformly in the board size and in \(U\).

## Why nonconsecutive integers cannot make a one-palette shortcut

Write an arbitrary palette in increasing order \(b_0<\cdots<b_{m-1}\), and let \(b_j\) be the repeated level. The absolute gradient multiplier at a nonanchor root outside \(U\) is
\[
 M(b,j)=
 \prod_{0\le i<k<m}(b_k-b_i)\ \prod_{i\ne j}|b_j-b_i|.
\]
Every difference in this product is at least the corresponding difference in a consecutive palette. For a fixed repeated position \(j\), its minimum is therefore
\[
 M_j^0=\left(\prod_{k=0}^{m-1}k!\right)j!(m-1-j)! .
\]
The other readouts from the same pattern cannot improve this scalar: roots in \(U\) read zero on the blind layer (the repeated pair survives differentiation), and the anchor derivative is minus the sum of the other derivatives, by translation invariance. Thus the usable multiplier of a single palette is exactly the displayed one, up to signs on indexed coefficients.

Set \(N=m-1=r-2\). The \(M_j^0\) are a common numerator \((\prod_{k<m}k!)N!\) divided by \(\binom Nj\). Their gcd is \(D_r\) by the factorial decoder, so their minimum equals their gcd if and only if the largest binomial coefficient in row \(N\) is a common multiple of the whole row. This occurs exactly for \(N=0,1,2,3,5\). The small rows are checked directly. For even \(N=2k\ge4\), the ratio of the central coefficient to its neighbor is \((k+1)/k\), not an integer. For odd \(N=2k+1\ge7\), the ratio of the central coefficient to the next lower one is \((k+2)/k\), again nonintegral. The positional gap bound above excludes every nonconsecutive palette in the remaining cases.

In particular \(r=5\) attains \(D_5=24\) by repeating level 1 or 2 in \(0,1,2,3\); \(r=7\) attains \(D_7=414720\) by repeating 2 or 3 in \(0,\ldots,5\). For \(r=6\), the central and adjacent repeated positions give \(2D_6=1152\) and \(3D_6=1728\), so the consecutive palette already provides the optimal pair.

## Two palettes always suffice by a finite CRT

Choose one initial stencil of multiplier \(M_0\), e.g. the consecutive palette with a central repeated level. Only the primes dividing \(M_0/D_r\) matter. For each such prime \(p\), the gcd of the consecutive multipliers is \(D_r\), so choose a possibly different repeated position \(j_p\) with \(v_p(M_{j_p}^0)=v_p(D_r)\). Translate its repeated level to 0 and label the remaining \(m-1\) values in any fixed order. Impose that ordered pattern modulo \(p^{v_p(D_r)+1}\) on the second palette. CRT joins these requirements coordinate by coordinate, with the repeated level 0 kept fixed. Choose the nonzero integer lifts distinct, adding multiples of the common modulus if necessary.

The multiplier is a signed polynomial in the palette coordinates; its valuation at each constrained prime is therefore exactly \(v_p(D_r)\), and every unconstrained prime already has the minimum valuation in \(M_0\). The universal factorial divisor divides both. Hence
\[
                         \gcd(M_0,M_1)=D_r ,
\]
and a two-row Bézout read recovers the primitive normalized coordinate. The same pair of palettes works for every chosen \(U\) when combined with any tetrahedron-cover or higher covering design used to choose the significant types. The price of sharing local optimal readings is a single second palette, not a separate global pattern for every prime.

This conclusion deliberately keeps one differentiated root. [Euler's two-root \(K_5\) stencil](https://app.slack.com/archives/C0CR5PHT4LR/p1796874622028559) uses a different observation channel and can lower the divisor, at the original palette size. The number of available levels, how many roots are indexed, and whether integer comparisons can be joined are three separate costs.
