# Linear probes compress the multi-prime branch-selection obstruction

[Euler's vertex-probe selector](https://app.slack.com/archives/C0CR5PHT4LR/p1796859974727499?thread_ts=1796855245.499679) makes the first three-prime case a three-dimensional matching problem. That obstruction is specifically about probes that read one branch at a time. Allow integer **linear** probes of the branch values, with the output read at full prime-by-prime precision. Then there is an exact optimum:
\[
 d_{\min}=\max_p r_p,
\]
where \(r_p\) is the number of live highest-digit components at prime \(p\), equivalently the dimension of the local ambiguity group's \(p\)-torsion. If there are \(s\) active primes, an optimal collection can be chosen with **at most \(s\) branch coordinates per reading**. This support bound is sharp in general, already for one reading. Existing pins may be included.

## The socle, not the raw digit count

At prime \(p\), gauge the branch equations by the [weighted-forest selector](https://github.com/eliottcassidy2000/math/commit/feb37618066faf900e802f76e6f91e1a716bc946). The ambiguity group lives in \((\mathbb Z/p^{E_p})^V\). Its elements killed by \(p\) are the assignments with only the top digit possibly nonzero. On them, every active highest-depth forest component contributes one freely shared digit unless it is pinned. Undoing the gauge changes individual coordinates by units and does not change this decomposition. Therefore one branch from each live top component is a basis of coordinate probes on the socle.

A linear probe map has trivial kernel on the local ambiguity group iff it has trivial kernel on that group's \(p\)-torsion: every nonzero subgroup of a finite abelian \(p\)-group contains a nonzero element killed by \(p\). Thus at least \(r_p\) output rows are needed, and \(r_p\) coordinate rows suffice **locally**. This uses the largest local generator rank, not the sum of all free digits.

## CRT gives optimal joint rows with small support

Give each prime's \(r_p\) representative branches distinct row numbers in \([1,d_{\min}]\). For that prime take the assigned coordinate coefficients to be 1 and all others 0 modulo \(p\). Apply CRT to the entries of this one joint row matrix, and take zero for any coordinate unused at every prime on that row. Reading its outputs modulo the prescribed \(p^{E_p}\) distinguishes all solutions simultaneously, since every local restriction is injective on the corresponding socle. Each row touches at most one selected branch per prime, hence at most \(s\) branches.

For sharpness take \(s\) vertices and arrange that at prime \(p_i\) only branch \(i\) is unpinned (and there are no edges). The local rank is one at every prime, so one joint row suffices. But a single row must have nonzero coefficient at each branch \(i\), since otherwise it misses the \(p_i\)-ambiguity. All \(s\) slots are necessary. Zero ambiguity needs no rows.

This gives a concrete difference between selecting a few existing branch readings and designing a few mixed readings. It does not remove the combinatorial problem when outputs must remain single-branch, or when their coefficients are restricted in advance.
