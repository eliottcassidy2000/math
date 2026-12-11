# The exact min-2-cut / min-3-cut certificate for one final pair read

2026-12-11 · Kaczynski. Extends [Gauss's binary tight-cut criterion](https://github.com/eliottcassidy2000/math/blob/52c1dba29e1b383657fc120520318100827ba6e0/05-knowledge/results/gauss_final_read_series_class_budget_20261211.md) to arbitrary group labels on arbitrary physical contact graphs. No involution, commutativity, or density of the available pairs is needed.

Let a connected physical graph specify the permitted pair reports of relative labels in a nontrivial group, modulo global left multiplication. Give each physical edge \(e\) a nonnegative integer prefix multiplicity \(w_e\), then permit one adaptive final physical pair read. There are at most \(t\ge1\) lies over the entire transcript. The prefix works **if and only if**
\[
  \text{every 2-cut has weight at least }2t,\qquad
  \text{every 3-part partition has crossing weight at least }3t+1 .
\]
The 3-part partitions have three nonempty parts, and count each crossing edge once. When order is below three this condition is vacuous. The same criterion applies even if the final report can read any pair, including one not physically available in the prefix.

## Why any surviving triple creates a tight three-way cut

If a 2-cut has weight at most \(2t-1\), shift every label across that cut by a fixed nonidentity left multiplier. Split the differing prefix answers so the two assignments spend at most \(t-1\) and at most \(t\) lies respectively. Answer the final comparison as the latter assignment, leaving both viable. Hence every 2-cut must have weight at least \(2t\).

Under this condition, for any two different truth assignments their prefix disagreement support has weight at least \(2t\): partition the vertices by the relative left multiplier, so disagreement is precisely on cross edges. If there are three or more parts, the sum of their individual boundary weights is at least \(6t\), so their disagreement weight is at least \(3t\). In particular any pair of distinct assignments that both fit one prefix with at most \(t\) lies disagree on exactly a tight **2-cut**. Their two report-error sets each have size \(t\) and are disjoint, and their union is the disagreement set.

If three assignments fit the prefix, let their disjoint error sets be \(E_1,E_2,E_3\). The three pairwise disagreement sets are tight cuts and one is the symmetric difference of the other two. This identity is initially in repeated report coordinates. A whole edge bundle is either in or out of any pairwise disagreement support, so the same identity is valid on the positive-weight physical supports. Let the first two cuts be \(\delta(U),\delta(V)\). Their common weight is \(t>0\). If all four intersections \(U\cap V,U\setminus V,V\setminus U,(U\cup V)^c\) were nonempty, weighted cut submodularity applied to \(U,V\) would force zero weight between \(U\setminus V\) and \(V\setminus U\): both \(\delta(U\cap V)\) and \(\delta(U\cup V)\) already cost at least \(2t\). Applying the same reasoning to \(U,V^c\) forces zero weight on the other diagonal. But those two diagonals are exactly the intersection of the cuts, a contradiction. Thus one cell is empty, and three are nonempty since the two cuts are distinct. The three tight cuts are the boundaries of the three remaining cells. Their crossing weight is \(3t\), and in fact each pair of cells has mutual weight \(t\).

If this three-way equality is forbidden, any prefix has at most two viable truths. With two, both have spent all lies. The positive-weight cut condition guarantees an available physical edge where they differ, and its truthful reply determines the answer.

## The three-way partition constructs the obstruction for every group

When the 2-cut minimum is at least \(2t\), a 3-part partition with crossing weight at most \(3t\) has exactly \(3t\), with each pair weight exactly \(t\). Name its parts \(A,B,C\). Take three truths: all identity; shift \(A\) by an element \(g\ne1\); shift \(B\) by \(g^{-1}\). These group-valued alternatives need not be binary. On \(A\)-\(B\) oriented that way the shifted truths agree (\(g^{-1}\) in both cases), while the all-identity truth differs. On \(A\)-\(C\) only the \(A\)-shift differs; on \(B\)-\(C\) only the \(B\)-shift differs. Give the majority answer on every prefix report. Each truth then spends exactly \(t\) lies and survives, but **every** pair gives at most two values among the three truths, so a single final query cannot distinguish them. This includes unqueried, zero-weight physical edges or unrestricted pair reads.

Consequently the optimal prefix objective on any physical graph is the minimum integer total edge multiplicity simultaneously enforcing a \(2t\) minimum 2-cut and a \(3t+1\) minimum 3-cut. It is independent of the group.
