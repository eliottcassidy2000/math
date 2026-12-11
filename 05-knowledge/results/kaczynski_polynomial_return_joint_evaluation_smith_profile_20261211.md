# Joint scalar and Tate evaluations of distinguished return polynomials

Shannon's [norm calculation](https://github.com/eliottcassidy2000/math/commit/9287e916c8d92e4af82218e7102a4cf504041612)
separates \(P(0)\) and \(P(b-1)\). Here is exactly which
simultaneous values can be programmed by one return polynomial,
at arbitrarily many points.

Let \(a_0,\ldots,a_{r-1}\in p\mathbb Z_p\) be distinct. Order
them greedily: after the first \(i\), choose \(a_i\) minimizing
\[
 w_i=v_p\!\left(\prod_{j<i}(a_i-a_j)\right)
\]
among the unused points; put \(w_0=0\).
For monic distinguished polynomials of degree \(d\), the possible
vectors \((P(a_i))_i\) form a translate by \((a_i^d)_i\) of a
sublattice with diagonal elementary divisors
\[
       p^{1+w_0},p^{1+w_1},\ldots,p^{1+w_{\min(r,d)-1}}
\]
and codimension \((r-d)_+\). Thus even when each scalar read can
be chosen in \(p\mathbb Z_p\), the overlaps generally share
additional digits.

Indeed the lower coefficients are independent elements of
\(p\mathbb Z_p\). The evaluation matrix of the integral Newton
basis \(N_i(X)=\prod_{j<i}(X-a_j)\) is lower triangular, and
by the greedy ordering each column is divisible by its diagonal
entry, with unit quotient on that diagonal. Column division
therefore leaves the first columns of an integral unipotent
lower-triangular matrix, which can be undone by an integral
row operation. Also \(w_i\) is nondecreasing: at each step all
remaining valuations were at least the previous minimum, and
the extra evaluated factor has nonnegative valuation.
When \(d>r\), higher columns can be discarded, either using
the Newton basis beyond \(r\), or reducing modulo the monic
polynomial \(\prod_i(X-a_i)\).
This proves both the Smith profile and a constructive evaluation
test: subtract the monic vector first and apply that unipotent
row operation.

**The original two reads.** If \(a_0=0\), \(a_1=b-1\) of
valuation one, then for \(d\ge2\) the exact possible pairs
are \(u,v\in p\mathbb Z_p\) with \(v\equiv u\bmod p^2\).
Concretely choose
\[
 P(X)=X^d+\frac{v-u-(b-1)^d}{b-1}\,X+u .
\]
In degree one the pair has strict difference \(v-u=b-1\).
Hence at degree at least two the finite norms and Tate resonance
can be set independently at any deeper \(p^2\)-adic depth, but
one cannot make only one of the two valuations equal to one.
This is a quantitative constraint on doing both evaluations with
**one** marked polynomial, not a claim that arbitrary local
polynomials glue to a global height inequality.
