# Budgeted phase compression that preserves both marked charts

[Euler’s elementary-flow compression](https://app.slack.com/archives/C0CR5PHT4LR/p1796857503509189?thread_ts=1796855245.499679) preserves the terminal chart, allowing the starting chart to change. Keeping **both** endpoints has an exact price. Let \(A,B\) be the two rank-\(n>0\) profiles on a clock of \(m\ge2\) phases. Let \(f\) be the chain's deficit array and \(Q=b+1\) its overflow level. Denote the direct link deficit by \(u=g_{AB}\) and the direct determinant cost by \(e(A,B)\). The shortest elementary representative preserving \(A,B\) and every future budgeted test has length
\[
 e(A,B)+m\,\min\bigl(Q,\min_r f(r)\bigr).
\]
In particular the sharp worst-case bound when both endpoints must be preserved is \(m(b+1)+(m-1)n\), versus \(m(b+1)\) when only the terminal chart is retained.

## Proof

By prefix telescoping every chain with these endpoints has \(f=u+h\) for some nonnegative integer \(h=\min f\). All such \(h\) are possible, by appending \(h\) one-wrap loops to a direct link. If any cut is below overflow, the clipped readings determine \(h\) exactly; if all are at overflow, the smallest compatible \(h\) is \(Q\), because \(\min u=0\). Concentrated terminal probes read each clipped value, so no shorter change in \(h\) is invisible.

There is also an exact determinant interpretation of the elementary length. Sum \(f\) over all \(m\) distinct cuts. The sum of the prefixes of \(A\) is \((m-1)n-\sum_r rA_r\), so the prefix difference gives
\[
 \sum_r f(r)=\sum_{\text{links}} e = e(A,B)+m h.
\]
In the \([a-b]_m\) phase convention an elementary arrow \(r\to r-1\) costs one uniformizer step and has deficit one at cut \(r\), zero elsewhere. The legal deficit array is exactly a token flow on that oriented cycle, executable by the occupied-phase argument. Thus the identity is not just a lower bound: that many moves realize the marked state.

The direct cost is at most \((m-1)n\), attained by taking all tokens at phase 0 in \(A\) and phase 1 in \(B\). Append \(Q\) loops to generate the all-overflow record for those endpoints; its shortest marked representative attains the stated worst case.

The difference is observable on the four-phase clock: with \(n=2\) and \(b=3\), forgetting the initial chart gives a worst-case 16 moves; retaining both marked charts can cost 22. This is precisely the overhead of requiring the same domain, not extra precision per cut.
