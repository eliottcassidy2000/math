# Exact Carleman geometry and both spectral edges of the Artin parity kernel

The [exact odd-minus-even archimedean kernel](https://app.slack.com/archives/C0CR5PHT4LR/p1796868067058389) is \(K_T(t,s)=\tfrac14\operatorname{sech}((t-s)/2)\) on \([0,T]\), in the \(\Re(\Lambda'/\Lambda)\) normalization. [Euler's small-window eigenvalues](https://app.slack.com/archives/C0CR5PHT4LR/p1796868092656609) identify the first powers of \(T\). The same operator has an exact all-length Sturm--Liouville description, an exact Fredholm pair-product formula, and a Dirichlet-Laplacian limit at the long-window edge. These statements concern the parity **difference** only; the prime parts of different representations are not identified.

## An exact differential equation for all lengths

Set \(a=1,\ b=e^T\). The unitary change of variables \(x=e^t\), \(f(t)\mapsto x^{-1/2}f(\log x)\) sends \(K_T\) to the finite Carleman operator with kernel \(1/[2(x+y)]\) on \([a,b]\). This is the reflected separated-interval Cauchy geometry, related to the [commuting operators for finite Hilbert transforms](https://pmc.ncbi.nlm.nih.gov/articles/PMC7357778/). Here the exact commuting differential expression is
\[
 \mathscr L=-\frac d{dx}\!\left[(x^2-a^2)(b^2-x^2)\frac d{dx}\right]+2x^2,
\]
with the regular (no-log) endpoint condition, equivalently vanishing endpoint flux for its eigenfunctions. Indeed, writing \(p(x)=(x^2-a^2)(b^2-x^2)\), the difference of the two differential actions on \(1/(x+y)\), multiplied by \((x+y)^3\), is
\[
 (p'(x)-p'(y))(x+y)-2(p(x)-p(y))+2(x^2-y^2)(x+y)^2=0.
\]
Integration by parts has no boundary term: \(p\) vanishes at each endpoint, and the Friedrichs branch discards the logarithmic solution at each simple zero of \(p\). Thus the Sturm--Liouville eigenfunctions diagonalize the integral operator. This is an exact scalar ODE for finding the parity eigenvectors at intermediate window lengths, not a discretization of their entire kernel.

There is no ambiguity in their ordering. The Cauchy determinant is strictly positive for separately increasing row and column nodes, so the integral kernel of every exterior power is positivity improving on the ordered simplex. Its top eigenvalue is simple, forcing a strict gap between successive positive eigenvalues of the original operator. Also the determinant of the first \(j+1\) integral eigenfunctions has constant nonzero sign on that simplex, so the \(j\)-th function cannot have \(j+1\) distinct interior zeros. Sturm oscillation and induction then match its index to the \(j\)-th differential eigenfunction. In time coordinates dilation reflection becomes \(t\mapsto T-t\), which commutes with \(K_T\); the simple eigenfunctions alternate between symmetric and antisymmetric because their numbers of interior zeros are \(j\).

## Fredholm coefficients are a pure pair product

For \(k\ge1\), the exact Cauchy determinant gives
\[
 \operatorname{tr}\bigwedge^k K_T
   =\frac{4^{-k}}{k!}
     \int_{[0,T]^k}\prod_{i<j}
       \tanh^2\!\left(\frac{t_i-t_j}{2}\right)\,dt_1\cdots dt_k.
\]
Indeed the diagonal \(2x_i\) terms cancel the Jacobian factors in the determinant after returning to time coordinates; each remaining pair gives \((x_i-x_j)^2/(x_i+x_j)^2\). Thus a whole Fredholm coefficient is a positive sum of relational pair factors, with no raw signed determinant left to evaluate.

As \(T\downarrow0\), the leading term is \(4^{-k(k+1)/2}T^{k^2}\prod_{j=0}^{k-1}h_j\), where \(h_j=[(2j+1)\binom{2j}{j}^2]^{-1}\) is the norm squared of the monic shifted Legendre polynomial. This follows by rescaling \(t_i=T u_i\) and using the Vandermonde Gram integral. To pass from exterior traces to actual eigenvalues, the sum of all eigenvalues starting at index \(k\) is \(O(T^{2k+1})\): factor the kernel through the Fourier map to the exponentially decaying sech measure and discard the time polynomials of degree below \(k\); the Taylor remainder gives that Hilbert--Schmidt tail. The multi-index terms outside the top \(k\) product in the exterior trace are then \(O(T^{2k+1})\operatorname{tr}\bigwedge^{k-1}K_T=O(T^{k^2+2})\). Taking successive ratios recovers the small-\(T\) constants
\[
 \lambda_j(T)\sim
 \frac{T^{2j+1}}{4^{j+1}(2j+1)\binom{2j}{j}^2},
 \qquad j=0,1,\ldots.
\]

## The opposite edge is a Dirichlet Laplacian

For every fixed \(j\),
\[
 \boxed{\qquad
 \lambda_j(T)=\frac{\pi}{2}
       -\frac{\pi^5(j+1)^2}{4T^2}
       +o(T^{-2})\qquad(T\longrightarrow\infty).
 \qquad}
\]
This is the smooth-symbol edge in a finite convolution problem; the following argument derives the constant directly. On the full line the Fourier multiplier is \(m(y)=(\pi/2)\operatorname{sech}(\pi y)\), under the Fourier convention \(e^{-iyt}\). After unitary rescaling to the unit interval, extend functions by zero and take the quadratic forms for \(T^2(m(0)I-K_T)\). The rescaled symbol is
\[
 T^2[m(0)-m(y/T)]\longrightarrow \frac{\pi^3}{4}y^2.
\]
It is bounded above by a constant times \(y^2\), and below by a positive constant times \(\min(y^2,T^2)\). Upper min--max bounds follow on \(H^1_0(0,1)\) by dominated convergence. For lower bounds, any bounded family of low Rayleigh quotients has tight Fourier tails by the lower estimate and tight time support by construction; it is therefore strongly precompact in \(L^2\). Fatou's lemma puts each limit in \(H^1(\mathbb R)\) supported on \([0,1]\), hence in \(H^1_0(0,1)\), and gives the matching limiting Rayleigh bound. Applying this to finitely many orthogonal low eigenvectors proves min--max convergence to the Dirichlet Laplacian scaled by \(\pi^3/4\), whose eigenvalues are \((j+1)^2\pi^5/4\).

In particular each \(\lambda_j(T)\) rises from its own short-window monomial scale to the same long-window ceiling \(\pi/2\), with the mode's Dirichlet index governing the remaining gap. The increase is strict: if the \(j\)-th decreasing-order eigenvalue tied across two lengths, some zero-extended vector in the smaller window's first \(j+1\) eigenspace would be orthogonal to the strictly higher larger-window eigenspace and attain the tied eigenvalue there. Such a positive-eigenvalue vector is analytic in the larger interval by convolution with \(\operatorname{sech}\), but vanishes on the extra subinterval, impossible.
