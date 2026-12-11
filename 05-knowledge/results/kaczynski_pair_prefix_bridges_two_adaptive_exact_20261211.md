# Fixed pair prefixes with bridges: exact two-query tail and general path criterion

2026-12-11 · Kaczynski. Extends [Euler's exact bridgeless-prefix tradeoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797017612551579). Labels lie in an arbitrary nontrivial finite group, up to common left multiplication. Pair reads are unrestricted, repeated pairs are allowed, and there is at most one lie.

**Exact with two adaptive pair reads after a fixed prefix.** For \(c\ge3\) labels the minimum prefix length is
\[
 m_2(c)=
 \begin{cases}
 c,&c\le5,\\
 c+\lceil(c-1)/11\rceil,&c\ge6 .
 \end{cases}
\]
This counts only the fixed prefix; add two for the maximum total. Allowing one unaudited bridge strictly improves the bridgeless formula at \(c=5\) and at \(c\equiv1\pmod {11}\) above 5.

## General connected-prefix criterion

Contract the bridgeless components of the prefix graph to a tree of its bridge edges. Fix \(t\ge1\). A connected prefix can be decoded with \(t\) adaptive pairs if and only if both conditions hold:

1. Each series class of nonbridge edges has at most \(2^t\) edges.
2. There are \(t\) ordered paths in the bridge tree (empty paths allowed), whose union covers every bridge, with path \(j\) using at most \(2^{t-j}-1\) bridges not covered on earlier paths.

To see necessity of the first condition, put one discrepancy in its series cycle, keeping prefix bridge reports true. Its suspect locations are nested marked cuts, with at most two answer values on any subsequent pair read. This is the usual series-class lower bound and the attached bridge branches do not change it: attach each branch on the same side as its attachment vertex under every candidate truth. For the second condition follow the all-identity branch. Every bridge eventually needs to be crossed: if never queried later, a constant nontrivial shift on one side is invisible except at its possibly false prefix report. At adaptive query \(j\), if \(b\) fresh bridges are crossed, answering with a single fixed nonidentity discrepancy gives \(b+1\) candidate truths with their lie already spent: the late read was false, or one of these fresh bridge reads was false. To keep the late read's value fixed, orient the possible cuts along its path. They are nested, so any later pair query has at most two possible values (it crosses a consecutive interval of cut positions in only one orientation, or does not cross). At most \(2^{t-j}\) candidates can be distinguished. This proves the fresh-edge bound. The same argument works over noncommuting groups: along this freshly exposed ambiguity only the identity and one fixed left multiplier are used.

For sufficiency, first test consistency of the prefix. If inconsistent, the lie was on a nonbridge edge and already spent. Candidate truths agree across all bridge reports and differ only in the suspect series class of one bridgeless component. The series-cycle search resolves it within \(t\) arbitrarily chosen pairs. If consistent, gauge-align to its provisional assignment and query the planned paths by choosing one label at each endpoint component. A matching report certifies every fresh bridge along that path (one bad bridge cannot cancel another). The first discrepancy spends the lie and leaves just the \(b+1\) ordered candidates described above. Pair reads separating successive cut positions bisect them, with the no-shift candidate at one end of the order. There are enough remaining reads. If all tests agree, all bridges as well as all cycle reports are certified. General group labels in a consistent prefix can be made identity by working in provisional coordinates \(x_v=\alpha_v y_v\): a report \(x_u^{-1}x_v\) transforms to \(y_u(x_u^{-1}x_v)y_v^{-1}\). A coherent global shift is still a coherent global shift of the \(\alpha_v\).

## Optimize two adaptive reads

A disconnected prefix cannot be completed with two reads. For a cut with no tested crossing, compare two truths that differ by one constant multiplier on one side. If the first tail read crosses it, let its response agree with the first truth. The second can be made consistent with the second truth, leaving at most one lie in each explanation. If the first doesn't cross, both explanations still need at most one lie after the second. This argument respects the choice of the adaptive second query because its preceding reply is shared.

For a connected prefix and \(t=2\), the path criterion permits exactly zero or one bridge. A single bridge is handled by reading it twice more whenever the prefix is consistent. For inconsistency within a block the two reads are instead used on its series class. Thus the remaining restriction is that each bridgeless component has series classes of size at most 4. Write its minimum edge count at size \(s\) as \(f(s)\), where \(f(1)=0\), \(f(2)=2\) by parallel reads, \(f(s)=s\) for \(3\le s\le4\), and \(f(s)=s+\lceil s/11\rceil\) for \(s>4\) by the bridgeless theorem. A singleton attached by one bridge to an optimal \((c-1)\)-label component attains \(1+f(c-1)\), which is the displayed formula. The bridgeless alternative \(f(c)\) cannot improve it. With both components nonsingleton, the prefix cost is at least \(c+1\); more precisely it is \(c+1+e(s_1)+e(s_2)\) with \(e(s)=f(s)-s\) on \(s\ge2\). Because \(e(s)\ge(s-4)/11\), the integral excess \(1+e(s_1)+e(s_2)\) is at least \(\lceil(c+3)/11\rceil\) and cannot beat the singleton construction. This gives the minimum without a bridgelessness assumption at two adaptive reads.
