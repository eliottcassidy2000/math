# How many final pair queries must adapt to retain the fully adaptive optimum?

2026-12-11 · Kaczynski. Uses [Euler's fixed-prefix and adaptive-suffix law](https://app.slack.com/archives/C0CR5PHT4LR/p1797017717257559), its [connected optimum](kaczynski_pair_prefix_bridges_all_connected_exact_20261211.md), and [Euler's fully adaptive pair optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797017428594609). Same model: any nontrivial finite group, arbitrary pair reads, one lie.

For \(c\ge3\) labels, let \(H=\min\{h:2^h\ge c+h\}\). The fully adaptive optimum is \(c-1+H\). The **least number \(t\) of final queries allowed to be adaptive** while still achieving this total is
\[
 t=
 \begin{cases}
 H-4,& H\ge5,\quad c+H\le5\cdot2^{H-3},\\
 H-3,& H\ge4,\quad c+H\le7\cdot2^{H-3}\quad\text{and not the first case},\\
 H-2,&\text{otherwise}.
 \end{cases}
\]
In every case an optimal bank with this minimal adaptive suffix can start with a connected fixed prefix. Allowing disconnected prefixes does not lower the minimal number of adaptive queries needed at the optimal total.

For proof, write the effective number of adaptive comparisons after charging the mandatory joins as \(k=t-j\) if the prefix had \(j+1\) components. Euler's formula gives total at least \(F_k(c)+k\), where \(F_k\) is the connected prefix cost. Any attainable effective \(k\) can itself be realized by starting with the optimal connected prefix and taking exactly \(k\) adaptive queries, so minimizing the necessary suffix lengths reduces to the connected case.

Write \(F_k(c)=c+e\). In the tree and cycle regimes \(e=-1\) or \(0\), attaining the optimum requires \(k=H\) or \(H-1\), respectively. The three-regime formula for \(F_k\) shows \(k=H-2\) always works with \(e=1\): its cycle ceiling is \(2^{H-1}-H+1\), strictly below \(c\) by minimality of \(H\), and its first excess level ends at \(2^H-H\), which is at least \(c\).

To test a smaller \(k\), set \(s=H-1-k\ge2\). We are in the positive-excess regime and need \(e\le s\). The prefix capacity with \(s\) excess reports is
\[
 c\le(2^k-1-k)+s(3\cdot2^k-1)
       =(3s+1)2^k-H .
\]
For \(s\ge4\), \(3s+1<2^s\), contradicting \(c>2^{H-1}-(H-1)\). The two remaining possibilities are \(s=3\) and \(s=2\), giving the displayed thresholds; effective tails must have \(k\ge1\). In the large \(H\) limit the thresholds occupy respectively about one quarter and one half of the dyadic band of label counts, leaving about one quarter requiring \(H-2\) adaptive queries. The base of two in this law is not the group alphabet size: until the faulty position is resolved, each marked-cut comparison only partitions a binary alternative.
