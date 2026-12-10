# Opposite marked chain insertions commute: an exact two-path-cover law

After correcting the [chain Smith block](tournament_endpoint_chain_insertion_smith_block_theorem_20261210.md), one can still use both directions of the insertion, but they are **not two digit choices at a fixed mark**. The operations commute and produce an exact bilinear count in two powers of two. The gluing information is a small set of two-path-cover counts, not just the two endpoint totals.

Fix a tournament \(T\) and one vertex \(v\), with \(U=T-v\) nonempty. In an outgoing insertion add \(p\) with \(v\to p\to U\); in an incoming insertion add \(q\) with \(U\to q\to v\). Always use the same \(v\), treating all previously inserted vertices as ordinary when defining the next insertion. On deleting \(v\), each new outgoing vertex is a source and each new incoming vertex is a sink. Consequently the final graph depends only on the totals \((a,b)\) of outgoing and incoming insertions: its deletion of \(v\) is the ordinal sum \(L_a\to U\to R_b\), where both exterior blocks are transitive, \(v\to L_a\), and \(R_b\to v\). This identifies the two orders of an outgoing/incoming pair explicitly, keeping the old vertices fixed.

## The response that composes

Let \((P,Q)\) range over ordered pairs of directed paths partitioning \(U\), with empty paths allowed. Put
\[
 \begin{aligned}
 C&=\#\{(P,Q)\}, &m&=h(U),\\
 C_P&=\#\{(P,Q): P\ne\varnothing,\ \operatorname{end}(P)\to v\},&
 C_Q&=\#\{(P,Q): Q\ne\varnothing,\ v\to\operatorname{start}(Q)\},\\
 C_{PQ}&=\#\{(P,Q):\text{both of the preceding conditions}\}.
 \end{aligned}
\]
Let \(h,R,A\) denote the old total, old count starting at \(v\) and old count ending at \(v\). In particular \(h=R+A+C_{PQ}\). Write \(X=2^a-1\) and \(Y=2^b-1\). The new Hamiltonian count is
\[
 \boxed{\displaystyle
 H_{a,b}=XYC+X C_P+Y C_Q+C_{PQ}+2m\qquad(a,b\ge1).}
\]
On the axes the corresponding formulas are
\[
 H_{a,0}=h-R+m+(2^a-1)C_P\quad(a\ge1),\qquad
 H_{0,b}=h-A+m+(2^b-1)C_Q\quad(b\ge1).
\]

**Proof.** Cut a new Hamiltonian path at \(v\). The two resulting lists, after removing the added vertices, are \(P,Q\). Within either list the ordinal sum forces its \(L\)-vertices first and its \(R\)-vertices last, in increasing order. Conversely any legal subset choices and \((P,Q)\) specify exactly one full listing. Let \(L_Q\) denote the left-chain vertices after \(v\), and \(R_P\) the right-chain vertices before \(v\).

* If both \(L_Q,R_P\) are nonempty, both comparisons across \(v\) are automatic, contributing \(XYC\).
* If only \(L_Q\) is nonempty, normally \(P\) must end in an in-neighbor, contributing \(X C_P\). If \(P\) is empty, the only exception is all of \(L\) after \(v\): no predecessor, and \(Q\) is a full path of \(U\), contributing \(m\).
* If only \(R_P\) is nonempty the dual count is \(Y C_Q+m\).
* If neither is nonempty, all \(L\) lie before \(v\) and all \(R\) after. With both chains present, both core port conditions are required, giving \(C_{PQ}\).

With \(b=0\), in the last case there are also the full \(P\)'s ending in an in-neighbor and with \(Q\) empty, contributing \(A\); this yields \(X C_P+m+C_{PQ}+A\). The other axis follows by reversal. An exact independent subset-DP replay of the two-flank formula matched 320 choices with core tournament sizes 2–6 and \(a,b\in\{1,2\}\).

For example take the directed triangle with marked \(v\). Its two-vertex deletion has \(m=1,C=4,C_P=C_Q=2,C_{PQ}=1\), so \(H_{1,1}=11\). The formula also explains the absence of a binary decoder from these two seemingly complementary moves: their order leaves no trace. For a fixed seed they realize at most \(O((\log M)^2)\) distinct values up to \(M\). In the interior each value is at least \(C2^{a+b-2}\), and the one-dimensional axis expressions either grow exponentially or are constant. Thus a coverage proof would need to move the mark or retain a genuinely noncommuting interface. The five cover counts are an exact input for trying such a coupling, not an assertion of Chan–Pak coverage.
