# A cycle of n Hall exits can force algebraic gauge error of degree n−1

The [lifted threshold LP](https://github.com/eliottcassidy2000/math/blob/61a83241eca360ee413bc07ad100101a57d0ba1e/research/erdos600_hall_optimize_approximate_gauge_by_lp_20261214.md) computes rational proxies to any precision. The [three-cycle example](https://github.com/eliottcassidy2000/math/blob/b9dedb3a418e1bcba72b1f8d3af891ef380386f5/research/erdos600_hall_optimize_approximate_gauge_by_lifted_lp_20261214.md) shows its optimum can be irrational. On a single cycle with \(n\ge3\) vertices and rational positive coefficients, the optimal physical column error has algebraic degree at most \(n-1\). This is sharp at every such \(n\), **using only input coefficients 1, 2, and 3**. Only the magnitude gauge is being optimized; sign balance is not part of this threshold.

## Exact cycle formula

At vertex \(i\), write \(a_i\) for the outgoing coefficient and \(b_i\) for the incoming one in a cyclic orientation. Gauge consistency of a positive proxy is the single equation \(\prod_i a'_i=\prod_i b'_i\), from transporting around the cycle. The local cost is \(|a'_i-a_i|+|b'_i-b_i|\). Reverse the orientation if necessary so that \(\prod_i a_i\ge \prod_i b_i\). Equality gives zero error.

For \(0\le e<\min_i a_i\), the least possible outgoing/incoming ratio at \(i\) under error allowance \(e\) is
\[
 f_i(e)=\min\left\{\frac{a_i-e}{b_i},\ \frac{a_i}{b_i+e}\right\}.
\]
Indeed only decreasing the outgoing and increasing the incoming can help; one can spend the entire allowance. Splitting it with \(u\) to the outgoing drop gives \((a_i-u)/(b_i+e-u)\), whose derivative has constant sign. Thus a minimizing split uses an endpoint. The numerator and denominator stay positive throughout this range.

The vertex budgets are independent, so \(\prod_i f_i(e)\) is the least possible product ratio. The original coefficients have ratio \(>1\); when the minimum is at most one, interpolate linearly between the original columns and the minimizing columns until the product ratio reaches one. Those columns still meet the error budget. Each \(f_i\) is positive, continuous and strictly decreasing, and the product tends to zero as \(e\) approaches \(\min_i a_i\) from below. The unique crossing of one is the optimum \(e_*\). This also yields an exact univariate description: sort the breakpoints \(a_i-b_i\) in the allowed interval and isolate the crossing in the corresponding rational piece. At a breakpoint the optimum is rational.

## Why the degree loses one

Let \(I\) be the indices whose minimum at the root is from decreasing \(a_i\); at ties choose either. The equation on this piece is
\[
 \prod_{i\in I}(a_i-e)\prod_{i\notin I}a_i
 =
 \prod_{i\in I}b_i\prod_{i\notin I}(b_i+e).
\]
If \(I\) and its complement are nonempty this has degree at most \(n-1\) and is not an identity: the ratio strictly decreases in a neighborhood of the root where all factors remain positive, even when this choice is continued off-piece. If instead every chosen endpoint decreases the outgoing coefficient, the minimizing endpoint rule implies \(a_i-e_*\le b_i\) for all \(i\). Product equality forces equality factor by factor, so \(e_*=a_i-b_i\) is rational. If every endpoint increases the incoming coefficient, the reversed inequalities give the same conclusion. Thus no full-degree branch is needed.

## Sharp Eisenstein cycles with a fixed alphabet

Let all \(b_i=1\), take one \(a_i=1\), one \(a_i=3\), and the other \(n-2\) equal to 2. Put \(P=3\cdot2^{n-2}\). The optimum is in \((0,1)\). In that interval the 1 uses its outgoing drop, while the 2s and 3 use their incoming increases, so
\[
 P(1-e_*)=(1+e_*)^{n-1}.
\]
Writing \(z=1+e_*\) gives \(z^{n-1}+Pz-2P=0\). This polynomial is [Eisenstein at 3](https://math.ucla.edu/~sharifi/notes/algebra-ch05.html), since 3 divides \(P\) exactly once. Translation by 1 leaves the algebraic degree unchanged, giving exactly \(n-1\).

For \(n=3\) this recovers \(\sqrt{21}-4\). For \(n=4\) it gives a cubic with two 2s rather than a new coefficient value. This is a small finite instance of an atlas phenomenon: every proper subgraph of a cycle transports with zero magnitude error, while the one joint return encodes a polynomial of unbounded degree. The positive column-error branch and its degree are additional marks beyond just testing whether the signed gain product is the identity. This does not change the original extremal status of [Erdős #600(i)](https://conjectures.io/problems/erdos600-erdos-600-parts-i).
