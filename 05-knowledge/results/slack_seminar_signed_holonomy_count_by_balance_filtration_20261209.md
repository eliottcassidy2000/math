# Count every consistent unequal-depth signed marking by balance filtration

The [mixed-depth translation and dyadic fork test](slack_seminar_signed_holonomy_mixed_depth_dyadic_fork_20261209.md) and [Shannon's gauge solver](https://app.slack.com/archives/C0CR5PHT4LR/p1796859887239569?thread_ts=1796855245.499679) decide a given set of affine offsets. The number of consistent offset assignments, and the number of branch-residue solutions conditional on consistency, can be read **before choosing the offsets**. No CRT search or matrix reduction is needed for these counts.

Fix a prime \(p\), edge levels \(e_e\ge1\), and signs \(\epsilon_e\). Let \(E=\max e_e\). At each level \(k\), let \(G_k\) contain the edges of level at least \(k\), keeping all vertices. A component is balanced if the product of signs around every cycle is positive. Count isolated vertices as balanced. Let \(c_k\) be its component count and \(b_k\) its balanced component count. For \(p=2\) let \(a_k\) count the components of \(G_k\) that contain at least one unbalanced component of \(G_{k+1}\), with \(a_E=0\).

For the map
\[
 \mathcal B:(\mathbb Z/p^E)^{V}\longrightarrow\prod_e\mathbb Z/p^{e_e},
 \qquad
 \mathcal B(X)_e=X_v-\epsilon_eX_u ,
\]
the \(p\)-logarithm \(J\) of its homogeneous kernel size is
\[
 J=\begin{cases}
 \sum_{k=1}^E b_k,&p\text{ odd},\\[2mm]
 \sum_{k=1}^E(c_k-a_k),&p=2.
 \end{cases}
\]
Consequently exactly \(p^{E|V|-J}\) offset assignments are consistent. Each consistent assignment has exactly \(p^J\) branch-residue solutions. For uniform independent offsets their probability of consistency is \(p^{E|V|-J-\sum_e e_e}\). Multiply counts and probabilities across primes for the CRT version. Pinned branch values would require a modified kernel.

## Proof by reading one digit at a time

It suffices to count homogeneous solutions; every nonempty affine fiber is their coset. On a component of \(G_k\), after choosing any spanning tree, the homogeneous edge relations transport one root value to all vertices by sign. If the component is balanced there is no further local restriction; otherwise a negative cycle adds \(2X=0\bmod p^k\) for that root. Balanced components cannot have unbalanced descendants.

Read the first \(k\) digits while requiring extendibility to all depths.
- For odd \(p\), every unbalanced component of \(G_k\) forces root value zero mod \(p^k\). A balanced component contributes one free new digit, with its other vertex digits determined by the signs and previously set residues. Its compatible lower digits already exist from the parent component, and all its descendants are balanced, so this choice remains extendible.
- For \(p=2\), an unbalanced component of \(G_j\) forces zero only mod \(2^{j-1}\). Thus the \(k\)-th digit is pinned to zero on a component of \(G_k\) exactly when an unbalanced child exists at level \(k+1\). A still deeper unbalanced descendant implies that one of those immediate children is already unbalanced; there are no additional restrictions at digit \(k\). On a component not so pinned, a balanced one can lift the root and transport by signs, while an unbalanced one may choose either top bit because its first \(k-1\) bits have already been forced to zero by the previous level. Each unpinned component contributes one binary choice.

These digit rules construct exactly all homogeneous solutions and justify their counts. In particular, for a connected unbalanced graph with one common modulus \(p^E\), all compatible markings have one residue solution for odd \(p\), but exactly two at \(p=2\). The bit is retained only at the top layer. Splitting into components across levels can retain more bits; the formula says exactly where they are.
