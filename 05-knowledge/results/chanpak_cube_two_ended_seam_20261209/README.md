# A two-ended Chan–Pak seam with a persistent unit repair

The [quartet scissors analysis](../tournament_cube_scissors_20261209/README.md) found that erasing the direction of the three-switch corridor erases its entire cubic signal. Here the directed read is a matrix of two-run path counts around a marked vertex. We hold its one-sided reads fixed, change its mixed read by two paths, and prove that both unbounded attachments preserve those two paths of difference. This is not yet a universal selector.

## 1. An all-order state for the marked vertex

Start from a tournament \(T\) with apex \(a\), deletion \(D=T-a\ne\varnothing\), \(H=H(T)\), and \(K=H(D)\). Let \(E,S\) count Hamiltonian paths of \(T\) ending and starting at \(a\). Let \(L=P_2(D)\) count ordered pairs of disjoint directed paths covering \(D\), allowing an empty slot. Let \(Q\) be the two-slot count on \(T\) with the second path starting at \(a\), and \(R\) the dual count with the first path ending at \(a\).

A right addition adds \(b\) which loses to all of \(D\) but has \(b\to a\). It sends
\[
(H,E,S,K,L,Q,R)\longmapsto
(H-E+Q,\;K,\;S,\;K,\;2L,\;2Q-K,\;R+L).
\]
Without the seam \(b\to a\), a Hamiltonian path is an old path not ending at \(a\), followed by \(b\). Paths using the seam correspond exactly to the split in \(Q\), by inserting \(b\) before the second path. For \(Q'\), place \(b\) either at the end of the first slot or at the end of the second; the latter placement fails exactly when the old second slot is the singleton \(a\), which has \(K\) choices. For \(R'\), placing \(b\) at the end of the second slot gives \(R\), while placing \(b\to a\) at the end of the first slot gives \(L\). The remaining coordinates follow by putting \(b\) last in a path starting at \(a\), or immediately before \(a\) in a path ending there. A left addition is the converse formula, exchanging \(E,S\) and \(Q,R\). A left and right addition commute as physical constructions, since the deletion is always the ordered join of a left transitive block, \(D\), and a right transitive block.

Put \(u=Q-K-L\) and \(v=R-K-L\). Right attachment doubles \(u\) and leaves \(v\) alone; left attachment does the opposite, and both double \(L\). After the first right move \(E=K\), after the first left move \(S=K\). After \(i\) additions on the right and \(j\) on the left the exact count is
\[
H_{i,j}=L2^{i+j}+u2^i+v2^j+J-(K-E)[i=0]-(K-S)[j=0],
\quad J=H+4K-E-S+L-Q-R .
\]
This follows directly by making \(H-L-u-v\) invariant after both reset moves. The count on the two-ended region can be inverted without guessing a near center: for prescribed \(N\),
\[
(L2^i+v)(L2^j+u)=L(N-J)+uv .
\]
Test the factor pairs against the two stated dyadic addresses, not just against their congruences modulo \(L\). The equations on the two axes are linear in \(2^i\) or \(2^j\). This solves exact selection for each fixed core, not across all cores.

## 2. A literal factor-1 shield on 41 and 43

Label four- and higher-order tournaments by scanning increasing pairs lexicographically from bit zero; a set bit reverses that increasing comparison. Take five-vertex deletion \(A\) with mask \(76\); its cyclic rotation symmetry is transitive. The new apex beats the vertices encoded by a second mask. At masks \(24\) and \(20\), i.e. \(\{3,4\}\) and \(\{2,4\}\), it has the two states
\[
(H,E,S,K,L,Q,R)=(41,9,6,15,120,57,78)
\quad\text{and}\quad
(43,9,6,15,120,57,78).
\]

The small mechanism is visible before counting whole paths. Define \(C_{ab}\) on \(D\) by counting ordered nonempty path pairs with first end \(a\) and second start \(b\). Each row and column of \(C\) has sum \(18\). With apex out-set \(U\), paths through the apex internally contribute
\(\sum_{a\notin U,b\in U}C_{ab}\).
At \(|U|=2\) this is \(36-(C_{ab}+C_{ba})\) on the chosen pair. The two within-pair weights are \(10\) and \(8\), so the mixed reads are \(26\) and \(28\). The one-sided margins did not change. This is the transport of the cube's idea: a difference suppressed by marginal reads reappears in the joint path count. It is not a claim that these six-vertex boards are the original four-vertex cube.

The recursed pair is
\[
120\,2^{i+j}-78\,2^i-57\,2^j+71
\quad\text{and that count plus }2
\qquad(i,j\ge1).
\]
For just right growth the pair reads \(42\cdot2^i+5,\;42\cdot2^i+7\) for \(i\ge1\); for just left growth it reads \(63\cdot2^j-13,\;63\cdot2^j-11\) for \(j\ge1\). In particular the right upper rail is always \(7(6\cdot2^i+1)\), and the lower rail is its immediately preceding odd integer. The unpadded base pair is 41/43. At \(i=3\) the pair is \(341,343\), and at \(i=4\) it is \(677,679=7\cdot97\).

### Any outside contact pattern on transitive flanks

The factor-1 assertion is stronger than the extreme endcap formulas. Place \(A\) in an ordered deletion \(B\oplus A\oplus C\) and let the apex contacts on \(B,C\) be arbitrary but identical between the two choices. Automorphisms of \(A\) act transitively and extend fixing both flanks. They make all mixed read coefficients from one marked site of \(A\) to a fixed outside site constant, so those terms depend only on the fixed number of out-contacts in \(A\). They also make every one-sided read constant on \(A\). When both endpoints are inside \(A\), the rest of the first path must contain all of \(B\), and the rest of the second all of \(C\). Their path choices multiply that mixed coefficient by \(H(B)H(C)\). Thus the difference remains \(2H(B)H(C)\). In particular it stays exactly two for **every** pair of transitive flanks, at every width, even with arbitrary apex contacts. All six other recorded readings agree, so this more general starting point can itself be endcapped.

This also explains why a single switch in this particular ordered-bounds strategy cannot stay unit-sized when a new nontransitive component is used as an outside scale: its count multiplies the shift. To preserve a unit step then requires cancellation or a genuinely different overlap, not merely more padding.

## 3. Independent matched repairs with coprime weights

An eight-vertex deletion \(B\) with mask \(177769913\) has \(K=389,L=5600\). Apex out-masks \(88,67\) give \(1627,1629\), with identical \(E=250,S=118,Q=2144,R=3758\). In the deletion \(A\oplus B\) both choices are independent and keep the common continuation readings. For the 5-block switch, the preceding proof works with the 8-block as a flank; its influence on mixed cross-block coefficients is uniform over the first block. For the 8-block switch, uniformity cannot be assumed, but an ordered join factors every cross-block coefficient into a one-sided read of each block. The two 8-block masks match all those reads.

More explicitly, for any two-block deletion \(D_1\oplus D_2\) with marked apex contacts, define a standalone profile \(H_i,E_i,S_i,K_i,L_i,Q_i,R_i\) for each block with the apex. Before the apex, the two-block mixed split with predecessor in \(D_1\) and successor in \(D_2\) contributes \(E_1S_2\), since all of \(D_1\) is then in the first slot and all of \(D_2\) in the second. The reverse block order uses a (possibly split) prefix of \(D_1\) and a (possibly split) suffix of \(D_2\), contributing \((R_2-K_2)(Q_1-K_1)\). The same-block contributions are their local mixed reads scaled by the other block's Hamiltonian count. Endpoint and slot margins factor by the same ordered-run accounting. Hence changing both masks changes the combined count by exactly
\[
778i+30j,\quad i,j\in\{0,1\}.
\]
The half-steps \(389,15\) are coprime, but the four choices do not already contain a unit difference. For instance the arithmetic cancellation \(26\cdot15-389=1\) requires the second local pair to have gap \(52\) with the same continuation, not just gap two. Repeating disjoint instances is not an automatic fix, since their deletion counts change the weights again.


### A physical Bézout cancellation with two nontransitive blocks

A search for neighboring repair slopes \(\delta/K\) found two genuinely nontransitive eight-vertex deletion blocks. Here \(\delta\) is half the local gap:

| deletion mask | ordered pair of apex out-masks | \(K\) | \(L\) | local \(H\)'s | common \(E,S,Q,R\) |
| ---: | ---: | ---: | ---: | ---: | --- |
| 262150667 | 241,234 | 89 | 2480 | 305,311 | 0,41,1332,525 |
| 205273167 | 58,139 | 237 | 4080 | 1295,1311 | 122,115,2130,2187 |

The repair slopes \(3/89\) and \(8/237\) are Farey neighbors: \(89\cdot8-237\cdot3=712-711=1\). Their join has independent physical shifts \(1422\) and \(1424\). Instead of insisting on individually small shifts, **take the two opposite settings**. Those settings have respectively \(2,602,577\) and \(2,602,579\) Hamiltonian paths and match the other six continuation registers. By the all-order recursion they stay two apart after any number of left/right steps. Their common deletion count is \(21093\), so this is not a factor-1 transitive outer dressing of the 41/43 pair.

For clarity the full two-block composition law in this orientation is
\[
\begin{aligned}
H &= K_2(H_1-E_1)+K_1(H_2-S_2)+E_1S_2+(R_2-K_2)(Q_1-K_1),\\
E&=K_1E_2,\quad S=S_1K_2,\quad K=K_1K_2,\quad L=L_1L_2,\\
Q&=(Q_1-K_1)L_2+K_1Q_2,\qquad R=L_1(R_2-K_2)+R_1K_2 .
\end{aligned}
\]
It applies to all marked ordered joins. For example, the formula for \(Q\) separates whether the second slot after the apex begins in the deletion of the first block or contains no vertices of that deletion. Empty paths are allowed only where stated.

In general a matched two-state block gives a point \((K,\delta)\); two blocks have a matched unit-gap opposite pair exactly when their determinant \(K_1\delta_2-K_2\delta_1\) is \(\pm1\). This is an exact physical version of the Farey selection problem, with the crucial caveat that a determinant-one pair alone does not place the center. The composition preserves the other readings, and can also be nested as a new matched block: the resulting unit-gap block has point \((K_1K_2,1)\), not one of the original fractions. So reapplying the construction changes the absolute-scale selector.


### Why fixed repeat copies cannot supply the next digit

For any list of ordered deletion blocks with two matching settings each, let \(P=\prod_i K_i\). Iterating the composition law makes every difference
\[
2\sum_i e_i\delta_i P/K_i,\qquad e_i\in\{-1,0,1\}.
\]
Consequently every half-gap is divisible by \(P/\operatorname{lcm}(K_1,\ldots,K_t)\). A unit repair in this geometry therefore requires the nonunit deletion counts to be **pairwise coprime** and, in that case, each \(\delta_i\) to be invertible modulo \(K_i\). Repeating the same nontransitive shield kills the unit irrespective of how the contacts are coordinated. For pairwise coprime \(K_i>1\), the target half-gap \(+1\) forces the sign in each block by
\[
e_i\delta_i(P/K_i)\equiv1\pmod{K_i}.
\]
If every forced sign is available and \(\sum_i|\delta_i|/K_i<1-1/P\), these congruences already imply the **exact** gap \(+1\): the signed sum is congruent to 1 modulo \(P\) and has magnitude strictly below \(P-1\), which excludes every other representative. The two explicit Farey blocks are far inside that bound. This is a local-to-absolute selector for the *repair*, not for its base count.

## 4. What remains

The usable invariant is stronger than constant \(H\), and different from proving a formal identity over arbitrary integer endpoint profiles. Both rails have physically realized continuations; arbitrary binary contacts on transitive flanks preserve their separation; and at the two-ended formula the remaining choice is exact multiplicative factor placement. A universal proof still needs a family of changing deletion blocks or flanks giving the requisite factor pairs at each prescribed absolute target. A fixed seed, its two endcaps, and finitely many matched switches are insufficient: the number of distinct produced values up to \(X\) is \(O((\log X)^2)\) for each such seed (in the interior the product term dominates when both exponents grow, and each fixed thin boundary has one exponential or is constant). This does not bound the richer family of arbitrary flank tags.

Run [the independent path replay](replay.js) to verify the first landings, all four simultaneous switches, and the unit shift over all 64 assignments of six transitive-flank contacts. Run [the full Bézout replay](bezout.js) for the four 17-vertex boards. This extends the earlier [one-sign growth investigation](../chanpak_repeatable_minus_machin_20261118/README.md), without claiming the missing two-sign return.
