# A smoothed finite cutoff for the Rule 30 inverse's parity rule

Euler's fair-prefix phase diagram says exact algebraic ties
can leave a same-parity winner. Strict winners have a simpler
finite classification and a quantitative smoothed bound.

Use the [inverse row update](https://github.com/eliottcassidy2000/math/commit/a28727d88522ae06c7ed1919ea925ce470df49ba),
with unsigned zero-side mass \(x\) and imbalance
\(\delta\in\{+1,-1\}\). Write \(C=x+\mathbf 1_{\delta=-1}\);
the row norm is \(2C-1\) for either sign.
Let \(C_*\) be the largest suffix potential and let \(\Delta>0\)
be its gap to the second largest distinct row.
After \(k\ge1\) fair prepends, the opposite-parity
certificate is exact whenever \(2^k\Delta\ge1\), and the
true zero-mass amplification is then \(2^{k+1}C_*-2\).

In fact at any fair step one can choose the new sign freely
via the next read. The new potential is \(2C\) for
positive sign and \(2C-1\) for negative, independently of
the previous sign. Thus the \(2^k\) continuations of a suffix
have potentials \(2^k C-b\) for all \(0\le b<2^k\) once each,
and final sign determined by the parity of \(b\).
Under the gap condition the two largest different-row norms
are realized by \(b=0,1\) from the winner. They have opposite
sign, hence no cancellation in row subtraction by the inverse
sign law. Their half-distance attains the general upper bound
from the two largest norms. This gives the explicit cutoff
\(k\ge\max(1,\lceil \log_2(1/\Delta)\rceil)\), with no rational
denominator estimate needed.

## Random heterogeneous suffix: no exponential union bound

Let the \(d\) suffix biases be independent with densities bounded
by \(B\) on \([\eta,1-\eta]\), for \(0<\eta<1/2\).
Then, for \(0<u\le1/2\),
\[
      \Pr(\Delta\le u)\ \le\ C_0 B d\,u/\eta
\]
with a universal constant \(C_0\), defining \(\Delta=0\) at a tie.
Consequently the probability that \(k\) fair sites still fail
to restore opposite-parity optimality is at most
\(C_0Bd\,2^{-k}/\eta\).

To see why the bound is linear in suffix depth, keep just
the largest potential in each sign. For prior sign champions
\(P=C_+\), \(M=C_-\), the two positive candidates at a new bias
\(q\) are \(P/q,\ M/(1-q)\); the negative candidates are
\(1+(M-1)/q,\ 1+(P-1)/(1-q)\).
A within-sign comparison is monotone: the two branches have
opposite derivative directions. The positive comparison has
derivative magnitude at least one, and the negative at least
\(\eta\), since after the first step \(P\ge(1-\eta)^{-1}\)
and never decreases. The first step starts with only one
available row per terminal branch, so needs no comparison.
Condition on all preceding biases in the backwards scan;
the chance either within-sign comparison lies within \(u\)
is \(O(Bu/\eta)\).

Every nonchampion within the same sign inherits its deficit
under either extension, with multiplier at least one.
Thus an eventual within-sign near tie must come from one
of those \(O(d)\) near comparisons, not from independently
testing all pairs of words. For the final cross-sign gap
compare four candidate pairs. Opposite denominator choices
give monotone differences with derivative at least one in
magnitude. Same denominator differences have the form
\(a/q-1\) or \(a/(1-q)-1\), up to sign; on the sublevel interval
where the gap is at most \(1/2\) their derivative magnitude
is at least \(1/2\). The same conditional density bound
finishes the estimate. This addresses actual total-variation
inversion after fair prepending, not coding capacity or
a statement about the central Rule 30 column.
