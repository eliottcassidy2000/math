# Comparable large Artin Pick blocks are unconditionally positive through logarithmic depth

[The integer-sample Artin Pick criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796867514258789) uses all orders of the completed-log-derivative kernel with its denominator centered on the critical line. There is a quantitative regime in which *every* block must pass, independently of Artin holomorphy or GRH. This identifies a concrete limitation on using just large real arguments or just small orders.

Fix an Artin representation of positive degree \(D\), and \(A>1\). Take any \(r\) distinct complex points \(s_j=1/2+P x_j\) with \(\Re x_j\ge1,\ |x_j|\le A\). For
\[
 r\le c_A\log\log P
\]
and \(P\) sufficiently large depending on the representation and \(A\), the matrix
\[
 K_{ij}=\frac{D_\Lambda(s_i)+\overline{D_\Lambda(s_j)}}{s_i+\bar s_j-1},
 \qquad D_\Lambda=\Lambda'/\Lambda,
\]
is **positive definite**, unconditionally and uniformly even for nearly coincident points. Taking the \(s_j\) to be comparable large integers or primes gives a special case. One can take \(c_A=(2\log[16(1+2A)^2])^{-1}\). Growth in the number of views, or significant differences in scale, cannot be skipped by testing arbitrarily late bounded blocks.

## Normalize out the near-collisions before estimating

Uniform Stirling and the absolutely convergent Euler derivative, on a fixed complex neighborhood of the possible \(x_j\)'s, give
\[
 D_\Lambda(1/2+P x)=\tfrac D2\log P+R_P(x),\qquad
 |R_P(x)|\ll_{\rho,A}1 .
\]
Here one may take a neighborhood of radius \(1/4\) of the convex compact set \(\Re x\ge1,\ |x|\le A\). Consequently \(PK=D\log P\,C+E\), where \(C_{ij}=1/(x_i+\bar x_j)\) is the Cauchy Gram and \(E_{ij}\) comes from a two-variable holomorphic kernel uniformly bounded on that neighborhood (treat \(\bar x_j\) as the second independent variable). Direct entrywise estimates would fail if nodes nearly collide.

Apply the invertible Newton divided-difference transform in each variable, forming a congruence. By Cauchy estimates and the divided-difference integral on the convex hull, the transformed error has entries bounded by \(O_{\rho,A}(4^{i+j-2})\), with indices \(i,j\) starting at one. Its operator norm is \(O_{\rho,A}(r16^r)\), independent of the gaps between nodes.

## Lower bound for the normalized Cauchy Gram

The Newton-congruent Cauchy matrix is the Hardy-space Gram of the functions
\[
 f_j(z)=\frac{(-1)^{j-1}}{\prod_{k\le j}(z+\bar x_k)}
 \quad (1\le j\le r)
\]
on the right half-plane; conjugating the choice of variable if necessary does not change its eigenvalues. This follows by taking divided differences of the Cauchy reproducing kernel. A Gram-orthonormal basis of the same space is
\[
 b_i(z)=\frac{\sqrt{2\Re x_i}}{z+\bar x_i}
            \prod_{k<i}\frac{z-x_k}{z+\bar x_k}.
\]
Indeed the factors in the product have modulus one on the imaginary axis, so the norms are one; the zero at every previous \(x_k\) makes \(b_i\) orthogonal to the span of the previous reproducing kernels. These assertions also follow by Laplace Plancherel with any consistent Hardy normalization.

To express \(b_i\) in the first \(i\) Newton functions, multiply by \(\prod_{k\le i}(z+\bar x_k)\). The numerator is \(\sqrt{2\Re x_i}\prod_{k<i}(z-x_k)\); expand it in the Newton basis at the reversed nodes \(-\bar x_i,\ldots,-\bar x_2\). Each order-\(h\) divided difference is bounded by
\[
 \sqrt{2A}\binom{i-1}{h}(2A)^{i-1-h}
\]
using the product derivative on their convex hull. Hence the change from the \(f_j\)'s to the orthonormal \(b_i\)'s has operator norm at most \(O_A(r(1+2A)^r)\), so the first Gram has least eigenvalue at least \(c'_A r^{-2}(1+2A)^{-2r}\). This exponential bound is independent of pair separations.

The normalized full matrix is thus strictly positive provided
\[
 \log P \gg_{\rho,A} r^3[16(1+2A)^2]^r .
\]
The asserted order range satisfies this inequality for all sufficiently large \(P\). Only the Euler half-plane and the [standard Gamma asymptotics](https://dlmf.nist.gov/5.11) were used. No zero hypothesis entered: the archimedean logarithm alone dominates at these simultaneously late comparable views after gap normalization.
