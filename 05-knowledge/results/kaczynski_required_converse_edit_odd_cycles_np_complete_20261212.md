# Required-converse tournament edit minimization is NP-complete for odd cycles

2026-12-12. [Euler's odd Frobenius-cycle formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797038789294699) is efficient because the trace-line cycle multiplicities have special parity. For a general input permutation with **only odd cycles**, minimizing the number of unordered-pair mismatches after applying the permutation, a freely chosen cut, and **required global converse**, over all starting tournaments, is NP-complete. The input permutation can be given explicitly; no large binary-encoded cycle lengths are needed.

## The orbit formula, for arbitrary odd cycles

Write \(\ell_i\) for the vertex-cycle lengths, and \(\alpha_i\in\{+1,-1\}\) for the product of the cut's switch signs on cycle \(i\). Each \(\alpha_i\) is independently attainable. Around an unordered-edge orbit, the product of the orientation comparison constraints dictates its edit cost, zero or one; when frustrated, choosing one mismatch suffices by orienting sequentially around the orbit. For an odd vertex cycle there are \((\ell_i-1)/2\) internal edge orbits, all frustrated by required converse independently of the cut. Between cycles \(i,j\), the \(\gcd(\ell_i,\ell_j)\) edge orbits each have odd length and cut product \(\alpha_i\alpha_j\), so are frustrated exactly when the two signs agree. Hence the edit minimum is
\[
 \sum_i\frac{\ell_i-1}{2}
 +\sum_{i<j}\gcd(\ell_i,\ell_j)
 -\max_{\text{cuts }C}\sum_{ij\in C}\gcd(\ell_i,\ell_j).
\]
This is also a polynomial verifier for a cut certificate.

## Encode a cubic MAX-CUT instance with odd prime factors

Start with an \(n\)-vertex cubic MAX-CUT instance with \(m\) edges, which is NP-hard by [Alimonti–Kann](https://doi.org/10.1016/S0304-3975(98)00158-3). Assign each graph edge its own odd prime \(p_e\), all lying in an interval \([P,P+\Delta]\) with \(\Delta<(P-1)/(2m)\) and \(P\) polynomial in \(m\). Such a block can be found deterministically: for large \(m\), sieve \([m^4,2m^4]\) and split it into \(4m\) equal integer subintervals. The prime number theorem gives more than \(4m^2\) primes in the whole interval, so one subinterval contains at least \(m\) and has the required relative width. Any bounded exceptional input sizes can be handled separately.

Give each original graph vertex the odd cycle length equal to the product of its incident primes. Between two such cycles the gcd is \(p_e\) for the corresponding graph edge, and one for every nonedge. Add \(n\) dummy fixed points (length-one cycles). The gcd weights on all \(2n\) cycles now consist of a complete graph of unit weights plus extra edge weights \(p_e-1\) on the original cubic graph. Whatever cut is used on the original \(n\) cycles, the dummy cycles can make the full \(2n\) cut exactly balanced, achieving the fixed unit-weight maximum \(n^2\). The remaining objective is exactly the original graph cut weighted by \(p_e-1\).

The weight intervals for different cardinalities do not overlap: an \(s\)-edge cut weighs at least \(s(P-1)\), whereas an \((s-1)\)-edge cut weighs at most \((s-1)(P-1+\Delta)<s(P-1)\). Thus an edit threshold tests the original MAX-CUT decision exactly. Each original cycle length is the product of at most three polynomial-size primes, so the explicit vertex permutation has polynomial length. All cycles are odd (either one or a product of three edge primes). This shows NP-hardness; the orbit certificate establishes membership in NP.

Without required converse this particular all-odd problem is trivial, since the empty cut allows every edge orbit to be oriented consistently. The hardness lies specifically in choosing a cut when comparisons must reverse.
