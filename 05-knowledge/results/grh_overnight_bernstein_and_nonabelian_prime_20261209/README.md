# Overnight GRH checkpoint: an exact scalar growth invariant and the first nonabelian prime test

This continues the [integer Pick test](../grh_real_integer_pick_matrices_20261209/README.md)
and [split-prime sign and conductor work](../grh_split_prime_one_sided_conductor_20261209/README.md).
Use the [independently checked Dirichlet proof](https://math.mit.edu/~drew/shortgrh/)
as baseline, not as a proof for general Dedekind zeta functions.
These two routes give exact targets and a nonabelian benchmark; neither
supplies the missing estimate.

## 1. One real derivative packet per degree, exact growth

For a number field K let \(\Xi_K\) be the usual entire, even-centered
completion with poles at 0 and 1 removed. Put
\(F(z)=\Xi_K(1/2+\sqrt z)\), an entire function of order at most 1/2.
Its zeros are \(\lambda=(\rho-1/2)^2\), counting each reflected
pair once (at the center use half the even multiplicity). The
genus-zero product gives \(Q(z)=F'(z)/F(z)=\sum_\lambda 1/(z-\lambda)\).
The sums below converge absolutely, since \(\sum_{\lambda\ne0}|\lambda|^{-1}<\infty\).

Fix \(a>1/4\) so the reading uses the ordinary Euler product. Define
\[
 m_j=\frac{(-a)^j}{j!}Q^{(j)}(a),\quad
 H_{j,k}=\sum_{i=0}^k(-1)^i\binom{k}{i}m_{j+i},\quad
 V_N=\sum_{j=0}^N\binom Nj |H_{j,N-j}|.
\]
With \(t_\lambda=a/(a-\lambda)\) and \(w_\lambda=1/(a-\lambda)\),
\(H_{j,k}=\sum_\lambda w_\lambda t_\lambda^j(1-t_\lambda)^k\).
Unconditionally the same sum without absolute values in \(V_N\)
is \(m_0>0\). On the line all \(t_\lambda\in(0,1]\), and hence
\(V_N=m_0\) exactly. Off the line there is an exponential rate:
\[
 \limsup_N V_N^{1/N}
 =\sup_\lambda (|t_\lambda|+|1-t_\lambda|)
 =\sup_{\rho=1/2+x+iy}
 \left(1-\frac{4a x^2}{(a+x^2+y^2)^2}\right)^{-1/2}.
\]
Thus subexponential growth at just **one** real sample is equivalent
to RH for \(\zeta_K\). Equivalently every scalar finite difference is
nonnegative. This gives more than the ordinary moment nonnegativity.

Proof of the growth formula: triangle inequality gives the upper
bound since the weights are absolutely summable. Fix positive integers
r,s and put \(b_\lambda=t_\lambda^r(1-t_\lambda)^s\).
The generating function of the ray \(H_{r\ell,s\ell}\) is
\(\sum_\lambda w_\lambda/(1-b_\lambda z)\). Nonzero b values
accumulate only at zero, so the sum is locally normally convergent
off the discrete pole set. Poles of equal b cannot cancel:
\(\operatorname{Re} w_\lambda>0\) since
\(\operatorname{Re}\lambda\le1/4<a\). Cauchy–Hadamard therefore
gives \(\limsup_\ell |H_{r\ell,s\ell}|^{1/\ell}=\max |b_\lambda|\)
when this max is positive. Stirling's formula for
\(\binom{(r+s)\ell}{r\ell}\) gives a lower growth bound, at any lambda,
of \(|t|^p|1-t|^{1-p}/[p^p(1-p)^{1-p}]\) for \(p=r/(r+s)\).
Approximate the best p, \(|t|/(|t|+|1-t|)\), by rationals to
obtain the claimed bound. For endpoint t=1 use \(V_N\ge m_0\).
The final formula comes from
\((a+|\lambda|)^2-|a-\lambda|^2=4a x^2\).
Geometrically it is the excess of the two lengths from 0 and 1 to
the same marked t, not an independent magnitude for each sample.
At high ordinate y a fixed a has relative sensitivity \(O_a(x^2/y^4)\);
a near \(x^2+y^2\) has sensitivity of order \(x^2/y^2\).
Every a remains independently sufficient as an all-order test.

The absolute-value ledger is essential in the absence of an
individual sign guarantee. For example, at a=1 take two central
atoms and conjugate synthetic squared zeros \(\pm i/8\). Then
all \(m_j\) are positive (the central weights contribute 2,
and the remaining weights and ratios each have magnitude <1).
Nevertheless the exact \(H_{8,1}\) violates the RH upper bound
\(m_0(8/9)^8(1/9)\), as the replay certifies. This is not a
counterexample about actual zeta zeros.

Finite prime certification: take \(a=(19/2)^2\), so the root comes
from s=10. On \(|z-a|\le a/2\), the corresponding real part of s
is at least \(\sigma_0=1/2+\sqrt{a/2}>1\).
The error in Q from removing rational primes above Y is
\(O_a([K:\mathbb Q]Y^{1-\sigma_0}\log Y)\) uniformly there by
absolute Euler convergence and the chain factor \(1/(2\sqrt z)\).
Call this bound \(\epsilon\). Cauchy gives error at most
\(2^j\epsilon\) in \(m_j\), then at most \(2^j3^k\epsilon\)
in \(H_{j,k}\), and at most \(5^N\epsilon\) in \(V_N\).
Thus finite violations are certifiable. No uniform bound in
N has been proved; small prime tails alone are not the needed
cancellation.

## 2. Strip off the proven abelian part before testing a sign

Let L/Q be Galois with group G and \(A=G^{\rm ab}\).
Let \(E=L^{[G,G]}\). The abelian field zeta has RH by the
independently checked Dirichlet theorem. By [Aramata–Brauer](https://matwbn.icm.edu.pl/ksiazki/aa/aa24/aa2438.pdf),
\(Z_V=\zeta_L/\zeta_E\) is entire, and RH for \(\zeta_L\) is
equivalent to RH for the remaining zeros. Here V is the actual
representation regular G minus the inflated regular A (an
orthogonal complement), and
\[
 \chi_V(g)=|G|[g=1]-|A|[g\in[G,G]].
\]
The poles at 1 have already canceled. For unramified primes form
\(A_V(X)=\sum_p\chi_V(g_p)(X-p)_+\log p\) and
\(Q_{\rm sq}(X)=\sum_{n\ge1}(X-n^2)_+\).
Then there exists a finite real \(\beta\) with
\(A_V+\beta Q_{\rm sq}\ge0\) eventually iff RH holds for this
quotient. Unlike the old whole-field test, **no dilation is
needed to cancel a pole**. At a hypothetical real off-line zero
the residue of the Mellin transform is negative because
it comes from \(-Z_V'/Z_V\). At a nonreal off-line zero it is
nonzero. The higher Euler terms are holomorphic in Re s>1/2.
The same Landau argument as the old test excludes both types:
the first real singularity of a nonnegative tail cannot have
a negative residue. Conversely under RH the integrated explicit
formula bounds the signed stream by \(O_L(X^{3/2})\).
For nonnegative beta, it suffices to check at fully split
prime knots and square knots: all other prime jumps are nonpositive.

There is an exact square-layer correction. The integrated full-Euler
weight minus \(A_V(X)\), divided by \(X^{3/2}\), tends to
\[
 \tfrac23 \nu(V),\qquad
 \nu(V)=|G|^{-1}\sum_{g\in G}\chi_V(g^2)
       =\#\{g\in G:g^2=1\}-\#\{h\in A:h^2=1\}.
\]
This is the Frobenius–Schur indicator, not a universally positive
square bias. Chebotarev gives the weighted prime average, partial
summation gives the factor 2/3, and powers at least 3 are
\(O_L(X^{4/3}\log X)\). Finitely many ramified primes cost
\(O_L(X\log X)\). The indicator is +2 for S3 and −2 for Q8.
On RH the least possible bias has infimum
\(\nu(V)+(3/2)\sup_u\sum_\rho e^{i\gamma u}/(\rho(\rho+1))\),
by absolute convergence and almost-periodic recurrence, with possible
equality sensitivity to lower-order errors. Averaging already forces
\(\beta\ge\nu(V)+2m_{1/2}\), where \(m_{1/2}\) is the central
zero multiplicity of the quotient. These are controls, not an
independent positive sign.

## 3. The explicit S3 benchmark

For nonnormal cubic K with Galois closure L and quadratic
resolvent E, regular character decomposition gives
\[
 \zeta_L=\zeta_E(\zeta_K/\zeta_\mathbb Q)^2 .
\]
This follows also by the cubic permutation character \(1+V_{\rm std}\);
the relative degree-two L-function is induced from a nontrivial
order-three Hecke character over E. In particular Dirichlet GRH
does not prove the needed order-three GRH **over E**.
For \(K=\mathbb Q(\sqrt[3]2)\), the standard character weight at
p different from 2 and 3 is 0 for \(p=2\bmod3\); for \(p=1\bmod3\)
it is 2 if \(2^{(p-1)/3}=1\bmod p\) and −1 otherwise.
It is simply the number of roots of \(x^3-2\) modulo p minus one.
Its Frobenius–Schur indicator is 1 (half the residual S3 value).
Thus this is a fully explicit nonabelian prime-only target that
can be compared against a known Dirichlet field without assuming
the nonabelian case. The replay checks every good prime through 199.
The issue remains the uniform scalar growth bound or the eventual
prime sign, not constructing the prime reader.
