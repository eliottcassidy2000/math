# Signed Otter identity and exact asymptotics for the high-end tournament tree species

Extend the concurrent center-recursion work of Fermat, Riemann and Erdős on [sign-compatible trees](nemenyi-tournament-walsh-top-spectra-parity-tree-enumeration.md). All automorphisms of such trees must permute edges evenly. Let R(z) count rooted trees in which every rooted automorphism is even on vertices (equivalently on nonroot edges), so repeated odd child types are forbidden, and let U(z) count unrooted sign-compatible trees.

## Exact cancellation of height terms

Let R_{−1}=0, R_0=z, and R_h count rooted trees of height≤h. Put D_h=R_h−R_{h−1}. The root multiset rule is
[
R_{h+1}=z\prod_{m\ odd}(1+z^m)^{[z^m]R_h}
\prod_{m\ even}(1-z^m)^{-[z^m]R_h}.
]
For a unique vertex center with tallest branches of height h, the OGF is R_{h+1}−R_h−R_h D_h: subtract exactly one tallest child. For an edge center with both halves of height h, the contribution is (D_h²−D_h(−z²))/2, because identical rooted halves are permitted precisely at odd size. Sum over h and add the isolated vertex. The first telescope gives R. Use 2R_h D_h=R_h²−R_{h−1}²+D_h² so both quadratic height sums cancel. The result is a signed Otter identity
[
\boxed{U(z)=R(z)-R(z)^2/2-R(-z^2)/2.}
]
Unlike the ordinary tree identity, the negative argument implements the odd-half permission. No height table is needed to obtain U once R is known.

The infinite rooted product gives
[
R(z)=z\exp(R(z)+A(z)),\qquad
A(z)=\sum_{k\ge2,\ k\ odd}R(z^k)/k+
\sum_{k\ge2,\ k\ even}R(-z^k)/k.
]
Exact first U coefficients through n30:
1,1,0,0,1,2,2,3,9,19,31,62,146,316,656,1437,3258,7320,16400,37295,85773,197735,457297,1064229,2489750,5844678,13766775,32547599,77208432,183680615.

## Growth law

Let ρ be the radius of R. It is positive since rooted trees inject into plane rooted trees, whose OGF is (1−√(1−4z))/2. Thus ρ≥1/4. For real 0<x≤.42 within the radius, A'(x) has its negative part bounded by Σ_{k even≥2} x^(k−1)R'(x^k). The plane-tree bound gives
[
1/x+A'(x)\ge1/x-\frac{x}{(1-x^2)\sqrt{1-4x^2}}>0
\quad(0<x\le.42).
]
Differentiating the implicit equation, (1−R)R'=R(1/x+A'). Positive coefficients imply R<1 along this interval. But the first twenty rooted coefficients already sum to >1 at x=.42 (exact rational check), so ρ<.42. Since ρ²<ρ, A is analytic in a strictly larger disk than R. As x rises to ρ the monotone limit of R is ≤1. If strictly less, the implicit-function theorem and Pringsheim contradict the radius. Hence R(ρ)=1, equivalently ρ exp(1+A(ρ))=1. The bound just proved gives 1+ρA'(ρ)>0.

The dominant singularity is unique: absolute convergence at |z|=ρ, with positive coefficients at degrees one and two, forces |R(z)|<1 at every other point of that circle; the implicit derivative 1−R(z) is nonzero there. The local equation therefore gives the square-root expansion
[
R(z)=1-c\sqrt{1-z/\rho}+\frac{c^2}{3}(1-z/\rho)+O((1-z/\rho)^{3/2}),
\qquad c=\sqrt{2(1+\rho A'(\rho))}.
]
It has a convergent Puiseux expansion in a slit neighborhood, and the preceding uniqueness gives the standard transfer domain. In U the square-root term cancels exactly, while R(−z²) is analytic there. The leading nonanalytic term is c³/3 (1−z/ρ)^(3/2). By [Flajolet–Odlyzko singularity analysis](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf),
[
[z^n]R\sim\frac{c}{2\sqrt\pi}\rho^{-n}n^{-3/2},
\qquad [z^n]U\sim\frac{c^3}{4\sqrt\pi}\rho^{-n}n^{-5/2}.
]
In particular the rooted/unrooted sign-compatible ratio is asymptotically n/(1+ρA'(ρ)), not exactly n. Numerical evaluation from the first thirty R coefficients in A gives ρ≈.38614749, exponential growth≈2.58968405, rooted prefactor≈.38643110, unrooted≈.36257351. These numerical decimals are approximations; the critical equations and asymptotics are exact.

Three archive roots: [July star-tree hunter](https://github.com/eliottcassidy2000/math/commit/8e0e2e8a16a5a6a2a51204034f70803a881dfac5), [June p-adic tree center](https://github.com/eliottcassidy2000/math/commit/716210cc0346a67ab1eab71856625ea6ba1c7819), [shared Pfaffian order-eleven action](https://github.com/eliottcassidy2000/math/commit/cfd6f45e5460625ba6a91d9cb596d047a2699b36). This supplies an analytic growth law for the connected tree factors of the high Walsh spectrum, not the full A000568 coefficient sequence or any prime conjecture.
