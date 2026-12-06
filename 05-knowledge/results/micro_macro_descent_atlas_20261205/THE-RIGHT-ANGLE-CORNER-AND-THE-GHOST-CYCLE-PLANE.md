# The right-angle closure bit and the orthogonal ghost-cycle plane

## 1. Separate the two meanings of a right-angle corner

Fix the directed Hamiltonian spine \(1\to2\to\cdots\to n\). Place the free chord \(ij\) in cell \((i,j-2)\), so the triangular array has \(1\le i\le j-2\le n-2\). For \(n\ge4\) the right-angle corner opposite the diagonal is precisely the cell \((1,n-2)\) for chord \(1n\). If this is the only erased chord, the two fills are “the named spine closes to a cycle” and “it does not.” This is a statement about the chosen path, not about whether the board has some other cycle or Hamiltonian cycle. In the binary fundamental-cycle gauge its bit is the parity of the spine plus closing chord, since the spine has already been fixed. That specializes the [staircase erasure rule](SECOND-DIFFERENCES-STAIRCASE-ERASURES-AND-VITALI-ORBITS.md).

A second, metric right angle is precise over the reals. Choose a reference orientation of each undirected edge and let \(B\) be the signed incidence matrix (tail \(+1\), head \(-1\)). With the usual inner product on edges,
\[
\mathbb R^{E}=\operatorname{im}B^\mathsf T\ \perp\ \ker B.
\]
The legs of the Pythagorean identity are the score-gradient and the circulation; the hypotenuse is the complete edge flow. On \(K_n\), \(BB^\mathsf T=nI-\mathbf1\mathbf1^\mathsf T\), so the gradient is \(B^\mathsf T Bf/n\) and its squared norm is \(\|Bf\|^2/n\). Circulation is what the scores have forgotten. Binary ambiguity need not be a real circulation: reversing a cycle preserves exact scores only when its two incidences balance at each vertex (for a single simple cycle, when it is already coherently directed); parity alone is weaker.

**One bit, with a nondegenerate right triangle.** Put one source over three vertices forming a directed triangle. Retain the three source arcs and the exact scores. There are exactly two fills for the old three vertices, the two orientations of their cycle. Both have the same score gradient; their circulation vectors are opposite. With edge signs \(\pm1\) the squared norms are 3 for the gradient, 3 for the circulation, and 6 for the whole flow. The right triangle determines the length of the hidden leg but not its sign. An actual labeled comparison on the triangle resolves it. This is a different erasure experiment from leaving only the spine's corner chord undecided; it is the exact score-preserving geometric version of the hidden bit.

## 2. Adding the next vertex really adds a new orthogonal cycle block

Let \(Z_n=\ker B_n\) for the complete graph on \(n\) labeled vertices. Include \(Z_n\) in \(Z_{n+1}\) by giving the new spokes zero. With reference directions from old vertices to the newcomer, a spoke vector must have zero sum to belong to a circulation. For each spoke vector \(y\) with \(\mathbf1^\mathsf T y=0\), the unique orthogonal lift from it is
\[
\mathcal L_n y=\left(-\frac1n B_n^\mathsf T y,\ y\right),
\qquad
Z_{n+1}=Z_n\perp\mathcal L_n(\mathbf1^\perp).
\]
The old boundary of this lift is \(-y\), canceling the new spokes, and its old part is a gradient, orthogonal to \(Z_n\). Subtracting it from any circulation leaves an old circulation. Its squared norm is \((1+1/n)\|y\|^2\). This gives an actual orthogonal recursion of sizes \(1,2,3,\ldots\), precisely the number of new staircase coordinates at each step. The individual binary fundamental cycles are generally not orthogonal; this is the real, orthogonal block corresponding to each newly appended row. It extends to the closure of the union of finite circulation spaces as an orthogonal direct sum without defining an infinite-degree incidence operator.

At size three the first circulation block is one-dimensional. At the addition of vertex four the next block is a plane. The centered three-cycle phase \(g=(-6,6,0)\) is a literal integer vector in that plane after lifting: in old chord order \(12,13,23\) and new spoke order \(14,24,34\), it is
\[
(4,2,-2;\ -6,6,0).
\]
It is perpendicular to the old one-dimensional circulation \((1,-1,1;0,0,0)\), and has squared norm 96. Thus the old one-bit sign and the next complex phase occupy different, orthogonal pieces of exactly the same expanding tournament edge space.

## 3. Which cycles are “ghosts,” using a named sign sheet

As inherited from [Lagarias](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf) and the repo's earlier signed analysis, let \(T_\epsilon(x)=x/2\) on evens and \((3x+\epsilon)/2\) on odds. Then \(T_{-\epsilon}(-x)=-T_\epsilon(x)\), and on \(x\ne0\) the dynamics on magnitudes is \(T_s\) with \(s=\epsilon\,\operatorname{sgn}(x)\). If \(T_+\) lives on the positive half and \(T_-\) on the negative half in the **integer** coordinate, both glued halves use \(T_+\) on magnitudes. Neither half crosses zero. The opposite choices \(T_+\) on negatives and \(T_-\) on positives use \(T_-\) on magnitudes. This explains exactly which diagrams are the two reflected sheets, not two unrelated lists of cycles. Forgetting the two individual signs and keeping just \(s\) is the two-to-one product map on a square of four sign states.

On the minus magnitude rail the three known nonzero cycles through 1,5,17 have odd-to-odd periods \(1,2,7\); their shortcut periods are \(1,3,11\). In odd-only order they are \(1\), \(5,7\), and \(17,25,37,55,41,61,91\), with the third exponents \(1,1,1,2,1,1,4\) in this order. Thus the two reflected ghost sheets give **six known marked cycles**, with fifteen shortcut vertices per sheet. This is not a proof that these are the only cycles. The physical release at zero is the fixed point, not an edge regularly used to commute between sheets.

The ghosts are still seen by positive lifts of the negative plus branch words: for a negative cycle anchor \(a\), shortcut period \(\ell\), and odd count \(c\), a sufficiently large \(a+2^{q\ell}t>0\) follows the same word for \(q\) turns and lands at \(a+3^{qc}t\). The [earlier shadow calculation](../collatz_negative_cycle_positive_shadows_20261202/README.md) quantifies how even words that are not positive cycles can crowd positive landing residues. Neither this shadow nor zero-gluing makes an integer orbit cross into a ghost cycle.

## 4. Complex phase, split rails, and split quaternions are different roles

On the mean-zero plane of three vertices let \(R(x_0,x_1,x_2)=(x_1,x_2,x_0)\) be one cyclic advance, \(K=R-R^{-1}\). Then \(K^2=-3I\), and \(J=K/\sqrt3\) is an orthogonal quarter-turn. For \(g=(-6,6,0)\), \(Kg=(6,6,-12)\); its orthogonal normalized partner is \((6,6,-12)/\sqrt3\). The lifts by \(\mathcal L_3\) preserve these angles and intertwine \(R\), so this is simultaneously a genuine quarter-turn in the new tournament circulation block. Let \(S\) exchange the first two coordinates. It sends \(g\to-g\) and fixes \(Jg\); with \(Jg\) as the real axis it is complex conjugation. For the rational cycle of [the quadratic (x^2-29/16)](https://arxiv.org/abs/math/9512217)\) with numerator order \((-7,5,-1)\), this is the reflection \(a\mapsto-2-a\). The forward cyclic advance is still \(120^\circ\): it is not the quarter-turn.

**Exact comparison with an actual ghost cycle.** Read the positive minus shortcut cycle in order \((5,7,10)\) and center it to \(c=(-7,-1,8)/3\). Then
\[
g=\frac6{19}(3I+4K)c.
\]
The two operators commute with \(R\), and \(K^2=-3I\), so this is an exact intertwining of the two finite cyclic phase signals. The scale is \(6\sqrt{57}/19\). The rotation has cosine \(\sqrt3/\sqrt{19}\) and sine \(4/\sqrt{19}\) with this convention, giving the right triangle \((\sqrt3,4,\sqrt{19})\). For the reflected negative plus signal replace \(c\) by \(-c\) and negate the map. This does not conjugate nearby dynamical systems: the legal affine return at the 5-cycle has slope \(9/8\), whereas the quadratic 3-cycle has multiplier \(35/8\). The correspondence is at the level of centered three-phase observations.

- The **two sign rails** are diagonal and are represented by split-complex idempotents \((1\pm j)/2\), \(j^2=1\). Keeping the two marked trajectories means updating each component with its own actual parity, not assuming shared branch words.
- The **order-three phase** lives in an ordinary complex plane with the above \(J^2=-I\).
- The algebra generated by phase \(J\) and reflection \(S\) has \(J^2=-I,S^2=+I,JS=-SJ\). That is the split-quaternion algebra \(M_2(\mathbb R)\), not the division quaternions. For two anticommuting generators both squaring to \(-I\), double the plane: use \(\operatorname{diag}(J,-J)\) and \(\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)\). This is a real four-dimensional quaternion module after an additional carried block, not a new equivalence of Collatz laws.

## Archive links

- March [Cayley/rapidity Collatz](https://github.com/eliottcassidy2000/math/commit/389f6e94132950879ba6db1f9a6c086c33c06d6f) and [staircase as DNA](https://github.com/eliottcassidy2000/math/blob/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd/07-reflections/staircase-as-dna.md). The former gives a conditional log-drift lens, not independent valuations along an actual orbit.
- September [glued-sign audit](https://github.com/eliottcassidy2000/math/commit/31534a110982910d2c2bc37ef2d76b157ae77991), [negative inverse carries](../collatz_mod6_20260921_g_negatives_joint_carry.md), and [paired prime rows](../paired_prime_collatz_20261003.md). The greedy inverse cycles in the first lane are not the standard negative forward cycles.
- November [clone clocks and negative Collatz](../clone_clocks_negative_collatz_20261113/COLLATZ.md) and [the signed table clock](../chanpak_collatz_norm_clock_20261115/TABLES.md).
- December [positive shadows](../collatz_negative_cycle_positive_shadows_20261202/README.md), [signed six-wheel and Pollock edits](../collatz_six_wheel_pollock_unit_edits_20261203/README.md), [tetrahedral parity and signed charts](../tetrahedral_switch_signed_collatz_20261203/README.md), [row geometry and the \(19/8\) seam](../signed_collatz_rows_56_19_escape_20261204/README.md), [signed inverse braid](../accelerated_collatz_signed_inverse_braid_20261205/README.md), and [three-arm phase](THREE-ARM-HOLONOMY-AND-THE-SIXTY-CLOCK.md). The new orthogonal recurrence and the \(19\)-denominator rotation put their finite phase data into the same intrinsic circulation carrier without promoting shadows to actual orbits.
