# Exact all-tail tradeoff for connected fixed pair prefixes

2026-12-11 · Kaczynski. Follows the [bridge path criterion and two-query optimum](kaczynski_pair_prefix_bridges_two_adaptive_exact_20261211.md) and [Euler's bridgeless prefix law](https://app.slack.com/archives/C0CR5PHT4LR/p1797017612551579). Any nontrivial finite group is allowed.

Suppose a fixed pair prefix must be connected, and the remaining adaptive budget is \(t\ge1\). Put \(L=2^t\), \(B=L-1-t\) and \(b=\min(B,c-1)\), where \(c\ge3\) is the number of labels. The exact minimum number of prefix reports is
\[
 \begin{cases}
 c-1,& c-b=1,\\
 c,& 2\le c-b\le L,\\
 c+\left\lceil(c-b)/(3L-1)\right\rceil,& c-b>L .
 \end{cases}
\]
Thus among connected prefixes the longest usable unaudited part can be taken to be one simple whisker. The result does not rule out disconnected prefixes when \(t\ge3\).

The bridge path criterion bounds the bridge count by \(\sum_{j=1}^t(2^{t-j}-1)=B\), and a whisker with any number up to \(B\) meets the criterion by consecutive batching. For a fixed bridge count \(b'\le\min(B,c-1)\), delete the bridges. The remaining \(b'+1\) components are each bridgeless and must have all series classes of length at most \(L\). At size \(s=1\) the minimum report count is zero; at \(2\le s\le L\) it is \(s\) (a parallel pair at size two); at \(s>L\) it is \(s+e(s)\), where \(e(s)=\lceil s/(3L-1)\rceil\) by the bridgeless theorem. Set \(e(s)=0\) on \(2\le s\le L\).

If every component is a singleton, the cost is \(c-1\) and requires \(b'=c-1\). Otherwise let \(k\ge1\) components be nonsingletons of sizes \(s_i\), so \(\sum_i s_i=c-b'-1+k\). The prefix cost is then at least
\[
 c+k-1+\sum_i e(s_i).
\]
One large component and \(b'\) singleton components on a whisker costs exactly \(c+e(c-b')\). This is optimal for that \(b'\). It is immediate when \(k=1\) or \(c-b'\le L\). Otherwise use \(e(s_i)\ge(s_i-L)/(3L-1)\), giving
\[
 k-1+\sum_i e(s_i)\ \ge\
 \frac{c-b'+(2k-3)L}{3L-1}\ \ge\ \frac{c-b'}{3L-1}
 \qquad(k\ge2).
\]
Round up; this bounds the excess by at least \(e(c-b')\). Finally the optimum is nonincreasing in \(b'\), so use all \(b\) available bridge slots. This simultaneously optimizes all bridgeless block sizes and the bridge-tree search, not only their separate counts.
