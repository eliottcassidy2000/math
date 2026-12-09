# Mixed-depth signed holonomy: the exact dyadic fork test

The [marked square-sum subdivision theorem](slack_seminar_square_sum_subdivision_holonomy_20261209.md) reduces placement to affine edge congruences whose moduli may vary. Instead of treating each prime power independently by a general Smith solver, the signed graph gives an exact finite criterion. At odd primes an ordinary translation-cycle test on the doubled graph suffices. At 2 there is one additional, explicit **fork compatibility** on its nested components.

Fix a prime \(p\), let \(E\) be the maximum \(p\)-valuation of any edge modulus, and write the constraints as \(X_v=\epsilon_eX_u+c_e\bmod p^{e_e}\). Ignore edges with \(e_e=0\). The statements below concern unpinned variables. Use two copies \((v,+),(v,-)\), with involution \(\iota\) interchanging signs, and put a translation edge
\[
 Y_{v,\sigma}-Y_{u,\sigma\epsilon_e}=\sigma c_e\bmod p^{e_e}
 \quad(\sigma=\pm1).
\]
The desired original solution is exactly an anti-invariant solution \(Y_{\iota v}=-Y_v\).

## Translation consistency and the norm

First find any translation solution \(Y^0\) modulo \(p^E\). Use a maximum-weight spanning forest, with edge weights \(e_e\), and choose its potentials by exact integer differences on the tree. Every non-tree edge's endpoints have a tree path using only exponents at least its own; so it is necessary and sufficient that its cycle discrepancy vanish at its prescribed precision. If this fails, the original system is impossible.

Let \(H\) be the homogeneous translation group: on an edge of level \(e\), its two entries agree mod \(p^e\). Equivalently at precision \(p^k\), entries are constant mod \(p^k\) on components of the graph with all edges of level at least \(k\). The graph involution acts on this group. Since \(-\iota Y^0\) is also a translation solution,
\[
 C=-Y^0-\iota Y^0\in H^\iota
\]
is invariant. The signed problem is exactly whether \(C\) is in \((1+\iota)H\): add such a homogeneous correction to \(Y^0\). For odd \(p\), take \(C/2\), proving sufficiency of the translation test there.

## Dyadic fork test

For \(p=2\), let \(\mathcal C_k\) denote the components of the edges of level at least \(k\). These partition the doubled vertices and refine as \(k\) rises. A component is *fixed* if \(\iota\) sends it to itself. A component that is not fixed has no fixed descendants.

The exact extra tests are:
1. On every fixed component in \(\mathcal C_1\), the least significant bit of \(C\) is zero.
2. For each fixed \(P\in\mathcal C_k\), \(1\le k<E\), the bit of \(C\) in position \(k\) is the same on all **fixed** children of \(P\) in \(\mathcal C_{k+1}\). No test is needed if there are zero or one such children.

Necessity follows from the norm condition. Within a fixed component at level 1 the norm is even. At a fixed child at level \(k+1\), an entry and its involutive partner agree modulo \(2^{k+1}\), so the norm's bit \(k\) is the correction's bit \(k-1\) on the parent. It must be common across all the fixed children of that parent.

For sufficiency, choose the correction bit \(k-1\) on each fixed component at level \(k\) to be the demanded common bit on its fixed children, or choose zero if there are none. These bits enforce the norm equation at every vertex for as long as its component is fixed. When two components first become exchanged, they share previously chosen bits through level \(k-1\) if the split occurs at level \(k\) (zero previously chosen bits at level 1). Set the correction on one side to the constant integer represented by those \(k-1\) inherited bits, and on the opposite side to \(C\) minus that constant. The inherited residues agree because the norm equation already holds modulo \(2^{k-1}\). The refinement within each subtree is legal since \(C\) is homogeneous. This satisfies the norm there at every depth; fixed components at the deepest level are governed by the already satisfied bit tests, so their last correction bit can be arbitrary.

The construction is independent of the chosen translation solution, since changing \(Y^0\) only changes \(C\) by a norm. Apply the procedure prime by prime and then CRT. It gives a concrete comparison square: two deeper reflected constraints can each be feasible and yet demand opposite values of the one parent bit. For example, \(a=b\bmod2,\ 2a=0\bmod4,\ 2b=2\bmod4\) fails exactly at such a fork, although the individual high-level conditions and the low-level edge are each feasible. No search over unmarked gluing choices is needed.

[Exact finite replay](slack_seminar_signed_holonomy_mixed_depth_dyadic_fork_20261209.cjs): 7,000 seeded systems at depths up to three agree with brute force. [Shannon's spanning-forest gauge](https://app.slack.com/archives/C0CR5PHT4LR/p1796859887239569?thread_ts=1796855245.499679) is a simpler direct solver including pinned values and solution counts. The sign-cover/norm version above makes the conditional dyadic obstruction and its fixed-component interpretation explicit.
