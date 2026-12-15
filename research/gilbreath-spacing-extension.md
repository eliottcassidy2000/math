# A spacing criterion for arbitrary bounded Gilbreath continuations

**PROVED.** A backward scan of a single right antidiagonal certifies a
block of future apices. It counts spaced nonzero heights, including
those above one. In the simpler setting of a binary suffix and a uniform
height cap \(H\ge2\), more than \((H-2)T\) ones suffice for \(T\)
new apices. That threshold is sharp for every dyadic \(T\).

**FINITE-EXACT.** At the consecutive-prime anchor \(1{,}742{,}563\), the
test admits **2,079** completely arbitrary further half-gaps in
\([0,65]\). All 2,079 new normalized apices are binary, and all 2,078
earlier new antidiagonals are complete in the suffix-mass sense. The
[earlier affine minimization](gilbreath_robust_unknown_continuation_frontier_20261214.md)
certified 375 complete steps at that anchor. The input bound applies
to the proposed continuation. This gives no uniform bound on prime
gaps or infinite supply of qualifying anchors.

## An invariant under appending one half-gap

Let \(D\) denote adjacent absolute difference. For the odd primes starting
with 3, write \(g_i\) for successive half-gaps and let
\(w_d=(D^d g)_{n-d}\) for \(0\le d<n\), the edge of a prefix of length
\(n\). The normalized apex \(w_{n-1}\) must be at most one to preserve
the original leading 1. Appending \(x\) replaces \(w\) by \(v\) with
\[
 v_0=x,\qquad v_{d+1}=|v_d-w_d|.
\]
The proof allows any nonnegative integer edge, including an abstract
one. Write \(P_j^w(d)\) for the maximum number of nonzero positions
in \([d,n)\) at mutual distances at least \(j\). The leftmost available
position can always replace the first chosen position. Thus, with
\(P(d)=0\) beyond the end, the scan is
\[
 P(d)=\begin{cases}
 P(d+1)&w_d=0,\\
 1+P(d+j)&w_d>0.
 \end{cases}
\]
Call the conditions for \(j\) steps
\[
 w_d\le1+P_j^w(d+1)\quad(0\le d<n),\qquad x\le1+P_j^w(0).             \tag{1}
\]

**Theorem.** Under (1), \(v_n\le1\). When \(j\ge2\), also
\[
 v_d\le 1+P_{j-1}^v(d+1)\quad(0\le d\le n),\qquad
 P_{j-1}^v(0)\ge P_j^w(0).                                          \tag{2}
\]
Consequently testing (1) once with \(j=T\), using the largest permitted
future input for \(x\), covers every word of length at most \(T\) in
that input range. At all intermediate stages with at least one step
left, every height is at most one plus the sum of all deeper heights,
the [complete interval criterion](gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md).
In particular those stages also admit a full one-step interval of
launches up to one plus their total mass.

**Proof.** First \(v_d\le1+P_j^w(d)\) by forward induction. When
\(w_d=0\) neither side changes. Otherwise a reflection gives
\(v_{d+1}\le w_d\), covered by (1), and a subtraction decreases the
old value by at least one whereas the packing count falls by at most
one. This proves the assertion at \(d=n\).

For \(j\ge2\), each nonzero \(w_k\) guarantees a nonzero value at
\(v_k\) or \(v_{k+1}\). Transporting each selected position this way
loses at most one in the separation. In particular
\(P_{j-1}^v(d)\ge P_j^w(d)\) at every starting address \(d\).
This proves (2) except possibly when \(v_d>1+P_j^w(d+1)\).
In this case \(w_d>0\), and \(v_d>w_d\) by (1). Thus \(v_{d+1}>0\).
Use this position together with the transported packing starting at
\(d+j\), which is far enough because \((d+j)-(d+1)=j-1\). Their
count is \(1+P_j^w(d+j)=P_j^w(d)\), finishing (2). ∎

The exceptional case is essential. Transport alone could spend the
mark at \(v_d\) itself, though the claimed allowance counts only
strictly later positions. The strict inequality recovers a distinct
mark at its neighbor.

## Boundaries and sharpness

The [sporadic binary wall](gilbreath_sporadic_binary_wall_retirement_20261213.md)
uses spaced unit pulses to lower a strip's maximum. The
[Pascal batch certificate](gilbreath-pascal-tail-batch-certificate.md)
charges inverse masks against a binary suffix. Here the spacing changes
at each step, and the check at every source height lets larger positive
entries pay too. For example \((3,0,2,0,1)\) passes (1) at \(j=2\)
for \(x\le4\), although its longest binary suffix has just one mark.
The old edge can be realized from a nonnegative row by working
backwards, choosing sums at each inverse absolute difference.

For a binary suffix containing \(W\) ones, at least
\(\lceil W/T\rceil\) can be selected, since each greedy choice
eliminates at most \(T\) ones including itself. If all earlier heights
and the future entries are bounded by \(H\ge2\), then \(W>(H-2)T\)
gives \(H-1\) selected positions and (1) holds. For \(H=2\) one mark
therefore protects arbitrarily long continuations.

For \(H\ge3\) and \(T\) dyadic, take the old edge of
\(n=(H-2)T\) ones. It is realized by \(n-1\) zeros followed by 1.
Append \(T-1\) zeros, then \(H\). After \(s\) zero appends the edge
bit at depth \(d\) equals \(\binom ds\bmod2\), by repeated prefix
XOR and the hockey-stick identity. At \(s=T-1\) the marks occur just
at \(d\equiv T-1\bmod T\), of which there are \(H-2\) in the length
\(n+T-1\) edge. The final input \(H\) therefore reaches height 2.
This also shows that spacing alone cannot be replaced by unscaled
total weight in a general multi-step guarantee. The construction
allows zero appends and does not claim sharpness for actual primes.

Completeness need not persist on the very last step. At \(T=1\),
\(w=(3,1,1)\) and \(x=3\) pass (1), and \(v=(3,0,1,0)\) has binary
apex but its first height exceeds one plus the remaining mass.
Conversely (1) is only sufficient. At \(T=1\) the edge
\((4,2,1)\) fails (1) but satisfies the full suffix-mass criterion.

## Finite controls

The [checker](../04-computation/experiments/gilbreath_spacing_extension.py)
uses Python 3.10 or later and NumPy.

    python3 04-computation/experiments/gilbreath_spacing_extension.py
    python3 -O 04-computation/experiments/gilbreath_spacing_extension.py

It checks (1)–(2) on every qualifying edge of lengths 1 to 7 over
\(\{0,1,2,3\}\), \(j=1,\ldots,5\), and every admitted input, for
79,298 one-step tests. It verifies the failure construction for
\(T=1,2,4,8,16,32\) and all caps 3 through 19.

The prime replay sieves odd primes through each anchor, verifies the
leading normalized heights by integer differences until the row becomes
binary and then obtains the remaining right edge by the reversed
binary Pascal transform. The table reports the largest \(T\) passing
(1) for that fixed cap, found by monotonicity and checked at \(T+1\).
No later prime or fabricated future edge is used in that test.

| Last prime | Half-gaps | Future cap | Certified steps |
|---:|---:|---:|---:|
| 38,873 | 4,094 | 36 | 119 |
| 38,873 | 4,094 | 64 | 64 |
| 84,047 | 8,191 | 36 | 239 |
| 84,047 | 8,191 | 64 | 130 |
| 1,742,563 | 131,072 | 65 | 2,079 |
| 1,742,563 | 131,072 | 80 | 1,679 |
| 1,742,563 | 131,072 | 100 | 1,336 |
| 1,742,563 | 131,072 | 128 | 1,039 |
| 1,742,563 | 131,072 | 256 | 515 |
| 1,742,563 | 131,072 | 512 | 256 |

For actual primes an indefinitely repeated proof would need new
qualifying suffixes with growing spacing or fresh integer information
before each certified block expires. The transport spends one unit of
spacing on every step, even one caused by a small input.
