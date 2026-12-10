# Exact Cauchy chart and certified finite matrices for the Artin gamma-parity operator

The Slack seminar obtained the parity kernel and its small-window eigenvalue asymptotics. The same operator has an exact rational finite-matrix approximation with a positive, explicit error at every fixed window length.

Let \(K_T\) denote the integral operator on \(L^2([0,T],dt)\) with kernel \(\frac14\operatorname{sech}((t-s)/2)\), the odd-minus-even archimedean difference in the \(\operatorname{Re}(\Lambda'/\Lambda)\) normalization. This statement does not compare the full forms when their prime or conductor terms differ.

## Two exact changes of perspective

1. Set \(x=e^t\). The unitary map is \(f(t)\mapsto x^{-1/2}f(\log x)\). The kernel on \([1,e^T]\) against Lebesgue measure becomes \(1/[2(x+y)]\).
2. Set \(u=\tanh((t-T/2)/2)\), with \(q=\tanh(T/4)\). Under the unitary map multiplying by \(\sqrt{dt/du}=\sqrt{2/(1-u^2)}\), the kernel becomes
   \[
      \frac1{2(1-uv)},\qquad -q\le u,v\le q.
   \]
   Indeed \(\operatorname{sech}((t-s)/2)=\sqrt{(1-u^2)(1-v^2)}/(1-uv)\).
   The centered chart is optimal among translations of the hyperbolic coordinate: it minimizes the maximum absolute value of the two endpoint coordinates, hence the geometric parameter for the monomial expansion.

In the second chart \(K_q=\frac12\sum_{j\ge0}|u^j\rangle\langle u^j|\). This converges in trace norm for \(q<1\). Polynomials are dense, so the operator is strictly positive on every nonzero function, though not bounded below by a positive multiple of the identity.

## Rational matrix and a simultaneous eigenvalue enclosure

Keep \(j=0,\ldots,m-1\). The nonzero eigenvalues of this rank-\(m\) truncation are the eigenvalues of the symmetric matrix
\[
 H_m(q)_{ij}=
 \begin{cases}
 q^{i+j+1}/(i+j+1), & i+j\ \mathrm{even},\\
 0,& i+j\ \mathrm{odd},
 \end{cases}
 \qquad 0\le i,j<m.
\]
The even and odd sectors separate exactly. The discarded operator is positive, and its norm is at most its trace:
\[
 0\le K_q-K_{q,m}\le E_m(q) I,\qquad
 E_m(q)=\frac{q^{2m+1}}{(2m+1)(1-q^2)}.
\]
This follows by bounding \(\sum_{j\ge m}q^{2j+1}/(2j+1)\). Each descending eigenvalue is therefore between the corresponding matrix eigenvalue (zero beyond rank \(m\)) and that value plus \(E_m(q)\). The same inequalities apply separately on the two reflection sectors, where one may omit the missing parity from the trace bound. This gives a monotonic sequence of finite-rank lower bounds on the full parity correction. The total trace is \(\sum_{j\ge0}q^{2j+1}/(2j+1)=\operatorname{artanh}q=T/4\).

When \(q\) is rational the matrix and bound are rational, and rational LDL inertia of \(H_m(q)-cI\) certifies the eigenvalue comparisons with rational thresholds \(c\) (choose nonsingular thresholds or count zero pivots). Since smaller centered intervals give unitarily equivalent compressions, rational brackets on \(q\) give two-sided eigenvalue brackets even for an irrational \(q\). Numerically evaluating an archimedean Fourier transform is unnecessary for these certificates. The operator-norm upper bound is only for the gamma difference; a certificate for the *whole* Artin form still needs the baseline and prime terms.

## Full exterior data depend only on unordered distances

The Cauchy determinant gives the \(k\)-th Fredholm coefficient (elementary symmetric sum of the eigenvalues):
\[
 e_k(K_T)=\frac{1}{4^k k!}
 \int_{[0,T]^k}\prod_{1\le i<j\le k}\tanh^2\!\big((t_i-t_j)/2\big)\,d^kt.
\]
To check the formula, write \(\frac14\operatorname{sech}((t_i-t_j)/2)=\frac{\sqrt{x_i x_j}}{2(x_i+x_j)}\); the Cauchy determinant denominator has diagonal factors \(2x_i\) and the remaining factors come in squares. Thus the exterior information is exactly a weighted complete graph of pairwise distances. Reversing signs of the directed distance labels does not alter it. This is a second-moment complete-graph perspective, not a rule encoding arbitrary tournaments. For example \(e_2(K_T)=T^2/32-\frac14\log\cosh(T/2)\), from the integral of the squared kernel.

For short windows the pairwise formula also reproduces the seminar's eigenvalue constants without digamma moments. Rescale \(t=Tz\); the first term is
\[
 e_k(K_T)\sim \frac{T^{k^2}}{4^{k(k+1)/2}}
 \prod_{j=0}^{k-1}\frac{1}{(2j+1)\binom{2j}{j}^2}.
\]
Here Andreief's determinant identity, or expanding the monomial Vandermonde followed by Gram–Schmidt, converts the integral of the squared Vandermonde on \([0,1]^k\) to \(k!\) times the product of the squared monic shifted-Legendre norms. With the geometric bound \(\lambda_j=O(T^{2j+1})\) above (uniformly bounded by a geometric sequence for small \(T\)), the products other than the first \(k\) eigenvalues contribute \(O(T^{k^2+2})\). The ratios of consecutive coefficients yield the same fixed-rank eigenvalue constants as Euler's exterior Fourier calculation.

## Known continuous comparator

The first chart identifies \(K_T\) with half the normal Gram operator of the truncated Laplace transform. That connection is in the known literature: [Lederman and Rokhlin, Part I](https://epubs.siam.org/doi/10.1137/140990681). For completeness, on \([a,b]=[1,e^T]\) the commuting differential expression is
\[
 -\frac{d}{dx}\!\left((x^2-a^2)(b^2-x^2)\frac{d}{dx}\right)+2x^2
\]
with its bounded endpoint eigenfunctions. Direct differentiation gives \(D_x(1/(x+y))=D_y(1/(x+y))\), and the coefficient vanishes at both endpoints, so integration by parts commutes on smooth functions. The finite rational certificate above uses the second chart and does not require the differential spectral machinery.
