# Temporal filters that would have to keep changing beside a periodic center

The [spatial rank theorem](RULE30-NIM-PASSAGE.md) already gives the unfiltered obstruction, including stronger asymptotic bounds on the west. Here we retain a predictor state and allow **temporal filters on different sites**, with the fastest path deciding which filters can be inverted. The spatial case below gives a direct finite bound for the same construction.

**PROVED for the singleton.** Let \(x_t(j)\) denote the bit at site
\(j\) and date \(t\), with \(x_0(j)=[j=0]\) and
\[
 x_{t+1}(j)=x_t(j-1)\oplus(x_t(j)\lor x_t(j+1)).
\]
Fix integers \(s\ge0\), \(p,R\ge1\) and \(E\ge 2s+p2^R\).
Suppose \(c_t=x_t(0)\) has period \(p\) on \([s,E]\).
For **each** \(\sigma\in\{-1,1\}\), the matrix
\[
   (x_{t+p}(\sigma j)\oplus x_t(\sigma j))_{
                     s\le t\le E-p,\ 1\le j\le R}
                                                               \tag{1}
\]
has binary rank \(R\). The rows witnessing rank may differ between sides.

Even nonlinear predictors fail. For each \(1\le b\le R\) there are
two dates in \([s,E]\) of the same phase modulo \(p\) with identical
bits at sites \(\sigma,\ldots,\sigma(b-1)\) and different bits at
\(\sigma b\). Consequently the outer bit cannot be any fixed function
of the phase and the inner bits. These conclusions are necessary for
a center plateau. **OPEN** whether they can hold for all late windows
of a single period.

## Proof by a finite state with one missing bit

The [two-column argument](../../../research/weil-rule30-single-impulse-no-two-periodic-stationary-columns.md)
uses a marked boundary. For either sign there cannot be dates \(a<a'\)
at which the two traces at sites \(0,\sigma\) agree for \(a'+1\)
consecutive samples starting at those dates. Invert
\[
   x_t(i-1)=x_{t+1}(i)\oplus(x_t(i)\lor x_t(i+1))
\]
toward the west, losing at most one date per site. Agreement reaches
site \(-a'\), zero at \(a\) but one at \(a'\) by the moving edge.

If the claimed collision failed at width \(b\), the outer bit would
be determined on the sampled interval by the phase and the \(b-1\)
inner bits. Together with the prescribed center this defines the next
inner state by the local rule. Among the \(2^{b-1}+1\) dates
\(s,s+p,\ldots,s+p2^{b-1}\), two dates \(a<a'\) have equal
inner state. Their two traces at \(0,\sigma\) therefore agree
through the remaining interval of the later date, including when
\(b=1\) and the inner state is empty. But \(E\ge2a'\), impossible.
A collision at width \(b\) now gives a vector in the row span of
(1) with first nonzero bit precisely \(b\), by telescoping between
the two dates in steps of \(p\). These vectors are triangular.

The same proof rules out a predictor with \(q\) internal states
fed the phase and the \(b-1\) inner bits, once
\(E\ge 2s+pq2^b\). Include its current state in the repeated state.
The predictor may start in any state.

## Allowing temporal filters

Use the forward shift \(S\). Consider any nonzero finite binary filter
\[
 H(t)=\bigoplus_{j=1}^b P_j(S)x_t(\sigma j),\qquad P_b\ne0.
\]
Set \(h=\max\deg P_j\),
\(b+k=\max_j(j+\deg P_j)\), ignoring zero polynomials.
Here \(k\ge0\). Either of the following conditions suffices.

* On the west, the maximum \(b+k\) occurs an odd number of times.
* On the east, only \(j=b\) attains the maximum.

Then \(H,c\) cannot both have period \(p\) on \([s,E]\) when
\[
                      E\ge2s+p2^{b+k}+h.                        \tag{2}
\]
In particular if the center is eventually periodic, **every** such
filter has unbounded binary linear complexity. This includes all
nonempty finite spatial XORs confined to one side, since then \(h=0\).

To prove (2), write \(y(t)=x_t(\sigma b)\). At time \(t\)
store the \(b-1\) inner bits and \(y(t),\ldots,y(t+k-1)\),
the latter list empty for \(k=0\). Given the center through
\(t+h\), no term in \(H(t)\) needs boundary data later than
\(y(t+k)\). Indeed the distance to site \(\sigma j\) from the
boundary is \(b-j\). Only a maximizing term can use this last bit,
and it must do so along the unique fastest path. On the west each
step in that path is a rightward XOR with coefficient one. Hence
the odd multiplicity gives coefficient one in \(H(t)\). On the east
only the direct boundary term uses this bit. Thus \(H(t)\) determines
\(y(t+k)\), after which one advances the stored state by one date.
The two periodic inputs now force a repeated state at two dates of
the same phase by \(s+p2^{b-1+k}\), and matching traces through
\(E-h\) on the later copy. This contradicts the marked edge.

For example the two tied west terms in \(x_t(-2)\oplus x_{t+1}(-1)\)
cancel their fastest path. The result is the OR of \(x_t(-1),c_t\).
The argument makes no claim of a periodic realization at this boundary.

## A criterion for a center proof

For each \(p\ge1\) it suffices to find arbitrarily late start dates
\(s\) and some \(R\ge1\) for which at least one matrix (1) is deficient
at \(E=2s+p2^R\). This would rule out every eventual period.
The criterion needs neither periodicity of any fixed neighbor nor
a fixed mask across windows. It requires an exact dependence across
a whole window. A count of individual neighbor mismatches does not
supply such a dependence.
