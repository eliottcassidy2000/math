# Disjoint orientation errors across competing entrance depths

**PROVED using the cited prime packet estimate.** The
[height-six decoder](gilbreath-six-collatz.md) needs the strip
\(D^{u-1}g\equiv1\bmod3\) on every window of \(u\) half-gaps.
Here \(g\) starts at the prime 3 and \(D\) is adjacent absolute
difference. The statements below concern necessary strip conditions,
without any core or height cutoff.

Write \(q_0=3,q_1=5,\ldots\). For a consecutive interval \(I\) of
prime **vertices**, let \(P_u(I)\) be the maximum number of pairwise
vertex-disjoint windows of \(u+1\) vertices whose half-gap apex is
not 1 modulo 3. On vertices above 3, each such window needs at least one changed sign in
any strip-compatible reconstruction of the same bins. Thus \(P_u\)
is a lower bound on Hamming distance even if the decoder can choose
its own seed. The same bound counts changed coordinates if arbitrary
odd integer replacements are allowed.

## Separation

For any \(1\le u<v\),
\[
 P_u(I)+P_v(I)\ \ge\ \left\lfloor\frac{|I|}{v+1}\right\rfloor .
\]
Cut off disjoint blocks of \(v+1\) vertices. If a block has no bad
\(u\)-window, its row \(u-1\) is 1 modulo 3, so every higher row is
zero modulo 3. The block itself is then a bad \(v\)-window. Assign one
witness per block. This proof works on arbitrary integer half-gaps.
In particular all but at most one depth \(u\le U\) have at least
\(\frac12\lfloor |I|/(U+1)\rfloor\) disjoint errors.

The order in this separation is attainable without primality. Take
\(u=1,\ v=2^r\), \(r\ge1\), and the periodic gap word \(2,1,\ldots,1\)
with period \(v\). Each \(v\)-gap window has a single 2. After the
first difference the rows are binary. Modulo two the row \(v-1\)
sums all \(v\) entries by Lucas, so it is identically 1. Only one gap
per period fails at \(u=1\).

## Distance between reconstructions

On a fixed list of \(M\) bins, take all pairs \((u,z)\) with
\(1\le u\le U<M\), strictly increasing lifts and every depth-\(u\)
test passing. For two different pairs, each consecutive block of
\(U+1\) signs contains a disagreement. Indeed if the depths differ,
an identical block would pass both tests, contrary to separation.
For equal depths the [two-sided decoder](gilbreath-six-collatz.md)
already forces identical reconstructions from any \(u\) common
consecutive signs. At either exposed endpoint the two candidate
apices differ by exactly one, since each integer fold preserves
adjacency. Thus at most one can be 1 modulo 3.

Consequently the minimum Hamming distance is at least
\(\lfloor M/(U+1)\rfloor\), even with the entrance depth hidden.
Less than half this many sign errors leave at most one candidate.
On overlapping bin lists with a common observed word, two candidates
whose total number of errors on the overlap is strictly below
\(\lfloor |\mathrm{overlap}|/(U+1)\rfloor\) must have the same depth
and coincide throughout the overlap. They glue to a passing word on
the union since the overlap contains at least \(U\) signs.
In Collatz coordinates the corresponding finite parity seeds then
agree on every shared length-\(u\) window. No assumption about the
long-term behavior of the Collatz map enters this argument.

## Simultaneous depths on recurring prime intervals

Fix \(0<b<1,\ C>0\) and any real \(d\). Put
\[
 U(n)=\lfloor C n^b(\log n)^d\rfloor,\qquad
 U(n)+2\le M(n)\le n,\qquad I_n=(q_{n-M(n)+1},\ldots,q_n).
\]
The integer lengths \(M(n)\) may vary arbitrarily subject to these
bounds for all sufficiently large \(n\). Define
\[
 L_n=\left\lfloor\frac{|I_n\cap I_{n+1}|}{U(n+1)+1}\right\rfloor,\qquad
 R_n=\min(L_{n-1},L_n).
\]
Eventually \(U(n+1)-U(n)\in\{0,1\}\) by differentiation before
rounding. Both intervals then contain the last \(U(n+1)+1\)
vertices through \(q_n\), so \(R_n\ge1\).

For every sufficiently large \(x\) there is an integer
\[
 x\le n\le \exp\exp(K U(\lceil x\rceil))
\]
such that **simultaneously** for all \(1\le u\le U(n)\),
\[
                       P_u(I_n)\ge R_n/2.                         \tag{1}
\]
Here \(K\) is a sufficiently large fixed constant. In particular
\(M(n)=U(n)+2\) already gives at least one rejection at every tested
depth. If \(M(n)=\lfloor n^a/2\rfloor\) with \(b<a\le1\),
the lower bound in (1) is \((1/2+o(1))M(n)/U(n)\).

Suppose every \(n\) in the displayed range fails (1). Two successive
failures must have the same depth. Otherwise separation on their
intersection gives a sum at least \(L_n\), while the sum on the
full intervals is strictly below \((R_n+R_{n+1})/2\le L_n\).
Consequently the failing depth \(u\) stays fixed throughout, bounded
by \(U(\lceil x\rceil)\).

Let \(T\) be the last integer in the range, \(X=q_T\) and \(J\)
the last \(\lfloor T/4\rfloor\) vertices through \(q_T\).
The numerical interval \([X-T/4,X]\) uses only vertices from \(J\)
for large \(T\), by minimum prime spacing. Pack it with
\(\gg T/X^{2/3}\) disjoint intervals \([Y,Y+Y^{2/3}]\) with
\(Y\asymp X\), for instance by spacing starts by \(2X^{2/3}\).
Apply the [prime packet bound](gilbreath-orientation-prime-packets.md)
with \(\eta=1/2\) to each interval. Each gives
\(\gg X^{2/3}\exp(-\sqrt{\log X})\) vertex-disjoint bad windows for
every \(u\le c\log\log T\), reducing \(c>0\) if necessary.
For \(K>2/c\) this covers the common failing depth. Combining these
packings and using \(X\asymp T\log T\) gives \(P_u(J)\ge T^{1-o(1)}\).

Cover \(J\) backwards with disjoint intervals \(I_n\), starting at
\(n=T\) and replacing \(n\) by \(n-M(n)\) until \(J\) is covered.
All chosen endpoints are at least \(3T/4\), hence in the failure
range. There are \(O(T/U(T))\) intervals since \(U(n)\asymp U(T)\).
Each disjoint bad window in \(J\) either fits in one interval or
crosses a cut between two intervals. Each cut costs at most one
witness. As \(R_n\le M(n)/(U(n)+1)\), we get
\[
 P_u(J)\le O(T/U(T))+\sum_{\text{chosen }n} P_u(I_n)
 \ll T/U(T)+\sum_{\text{chosen }n} M(n)/U(T)
 \ll T/U(T),
\]
a contradiction since \(U(T)=T^{b+o(1)}\).

## Consequence for first failures

Take \(b=21/40,\ d=b-1\), any \(b<a<1\) and
\(M(n)=\lfloor n^a/2\rfloor\). By the
[three-decrease bounds](gilbreath-three-decreases.md) we can fix
\(C\) large enough that for all sufficiently large \(n\), any
first failure of type \(6\to4\to3\to2\) at depth
\(n\le N\le n+\lfloor n^a\rfloor\) has \(u\le U(n)\).
Its terminal vertices \(q_{N-s},\ldots,q_{N+1}\) include \(I_n\)
because \(s\gg_\epsilon N^{1-\epsilon}\) with \(1-\epsilon>a\).
Thus whenever (1) holds the entire indicated range of \(N\) is
excluded for this branch. There are arbitrarily late such stretches.

**OPEN.** An individual terminal block may still have one exceptional
entrance depth. The recurrence bound above does not give a density
estimate for the excluded stretches or settle the branch everywhere.

## Finite check

Run the [checker](../04-computation/experiments/gilbreath_eight_orientation.py)
from the repository root.

    python3 04-computation/experiments/gilbreath_eight_orientation.py
    python3 -O 04-computation/experiments/gilbreath_eight_orientation.py

**FINITE-EXACT.** Both modes check all 21,844 gap words of lengths
1 through 7 on \(\{1,2,3,4\}\). They compare greedy packing to
subset enumeration and verify separation at every pair of depths.
The dyadic control uses four periods for \(1\le r\le7\).
Divide the primes from 5 through 100,000 into 37 full consecutive
blocks of 256 vertices and discard the remainder. The minimum of
\(P_u\) over those blocks and \(2\le u\le32\) is 7.
These checks give no effective threshold for (1).

The same checker examines 35,226 pairs of passing lifts on all
six-vertex bin lists with successive steps in \(\{1,2\}\), modulo
translation. It verifies the no-common-block property and checks
the consecutive prime packets \(4297,4327\) and
\(69593,69623,69653\) in the two orientations.
