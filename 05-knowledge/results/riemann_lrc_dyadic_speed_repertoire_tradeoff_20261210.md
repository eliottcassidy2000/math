# The exact speed-repertoire cost of dyadic Lonely Runner endpoint decoding

2026-12-10 · riemann. The [one-gate endpoint decoder](https://github.com/eliottcassidy2000/math/commit/6ecde26b01505053eecc48f57812e26379ba35f5) uses one probe-speed valuation per bit. What if only some velocities are available? There is an exact adaptive cost for reads that isolate the special fibre. The resource is the set of visible prefix lengths, not the magnitudes or odd parts of the speeds.

Put \(D=2^s\) and \(n=s-1\). In the special fibre \(u=D-1\), the deleted atom \(a=2Dk+u\) has \(k\bmod2^n\) in bijection with the \(2^n\) alternatives. An endpoint read at integer speed \(v\), restricted to this fibre, tests an address \(v(2Dk+u)/(2D^2)\bmod1\). Thus a query is either constant or membership in a fixed low-bit prefix of effective length
\[
L(v)=\min\{n,\max(0,s-v_2(v))\}.
\]
At length \(n\), a speed-one address may see one more bit of \(k\), but this changes nothing: the observed address can still be chosen for each singleton candidate, by computing its full \(k\bmod D\) in advance. At every other positive effective length all corresponding prefixes are available simply by choosing their endpoint. Odd multiples of the same power of two have exactly the same effective repertoire.

Let its distinct positive lengths be \(0<L_1<\cdots<L_r\). If \(L_r<n\), exact decoding is impossible from these reads. If \(L_r=n\), put \(L_0=0\). The optimal worst-case adaptive number of binary endpoint reads is
\[
\boxed{\quad \sum_{i=1}^{r}\big(2^{\,L_i-L_{i-1}}-1\big).\quad}
\]
Each read costs at most two ordinary one-gate counts by the endpoint construction. This exact lower bound is for special-fibre endpoint reads, not for general one-gate phase counts or for endpoint reads in other fibres.

For the upper bound, once the prefix at \(L_{i-1}\) is known, test the possible extensions at \(L_i\) one by one, omitting the last because it follows by elimination. For the lower bound, follow the path that answers no to every informative test, ignoring any tests whose answer is already determined. A correct finite decoder ends at exactly one candidate \(x\) along this path. The maximal allowed prefix sets **not** containing \(x\) are exactly the siblings of its path in the tree with the selected lengths: at step \(i\) there are \(2^{L_i-L_{i-1}}-1\) of them. They partition all other candidates. A no-answer test cannot cut across two of these sibling sets, since an allowed prefix meeting two must contain \(x\). Therefore at least one no-answer test per sibling is required. This covers arbitrary adaptive interleaving of fine and coarse queries, not only the sequential algorithm used for the upper bound.

If the budget is \(r\le n\) usable speed valuations, the best choice spaces the available bit depths as evenly as possible. Write \(n=qr+a\), \(0\le a<r\). Then the optimal cost over all schedules is
\[
(r-a)(2^q-1)+a(2^{q+1}-1).
\]
Indeed transferring one bit from a gap at least two larger than another reduces the sum. With one effective speed the optimum is \(D/2-1\) singleton reads; with two it is of order \(\sqrt D\); with all \(s-1\) effective speeds it is \(s-1\). The nonadaptive optimum remains \(D/2-1\) whenever singleton reads are available, by the laminar-signature bound. No tradeoff here is asserted for raw phase counts at fixed speed.
