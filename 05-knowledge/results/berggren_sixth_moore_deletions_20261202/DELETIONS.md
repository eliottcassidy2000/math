# Which deletions carry the sixth Mersenne height?

**PROVED with finite-exact cases.** The circular deletion census has **526** nontransitive types at its original height cutoff. No height cutoff gives exactly 536 types under the same counting convention. At the sixth Mersenne height $63$, every optimal circular repair uses the same seven-site **transitive** deletion. There are two repair addresses for each of the two converse minimal landings, with circular parent heights 65 and 95.

The physical step from height 31 to 63 takes exactly **two** arc reversals across tournaments of any order. It cannot be achieved by adjoining any number of vertices while preserving the old tournament. One strictly increasing realization is $31\to37\to63$.

## How 536 is skipped

The universe consists of nontransitive locally transitive tournaments of height $H\le L$, where $H$ counts directed Hamiltonian paths and isomorphism preserves orientation. Each is a regular odd carousel with its vertices inflated to transitive blocks. Its word of positive block sizes is taken up to cyclic rotation. The prior downset recurrence gives 526 types, with 329 distinct heights, at $L=7\cdot65537=458759$. The separate transitive branch of the original inverse trims to sizes 2 through 20. Including those nineteen trimmed bodies gives 545 tested types. Without trimming, the transitive branch has one type at every positive order. [Block representation and counting convention](../shadow_entropy_prescribed_switch_20261202/CIRCULAR-HEIGHTS.md) · [Transitive trimming](../shadow_entropy_prescribed_switch_20261202/ONE-EDIT.md)

Extending the downset through $468719$ gives the following counts. The two new words at the last step are $(1,1,2,2,2,1,3)$ and $(1,1,3,1,2,2,2)$, which are converses. Monotonicity in $L$ now excludes 536 at *every* cutoff in this universe.

| Inclusive cutoff | 458,759 | 467,177 | 468,718 | 468,719 |
|---|---:|---:|---:|---:|
| Nontransitive isomorphism types | 526 | 535 | 535 | 537 |

## All optimal circular parents of height 63

Every tournament of height 63 is an ordered join of a transitive prefix, one eight-site strong core, and a transitive suffix. Indeed height multiplies over strong components. A nontrivial strong component has height at least three, and a decomposition of 63 into two or more available factors greater than one would require 7 or 21, both impossible. Busch's sharp lower bound exceeds 63 from order nine onwards. The exhaustive small-order classification finds exactly two strong owners through order eight, both at eight and mutually converse. One has outgoing row masks $A=(238,236,248,240,195,16,160,32)$ on labels $0,\ldots,7$. [Forbidden heights, THM-1370](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [Strong order bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) · [Eight-site classification and row masks](../chanpak_63_octonion_and_transitive_port_barrier_20261202/README.md)

Reaching height 63 from a circular parent requires at least two arc reversals. Hence both arcs of an optimal two-edit realization lie inside the core, since restricting the parent to the core gives a circular tournament. The restricted parent is nontransitive by the two-chord congruence: any height divisible by seven within two flips of a transitive tournament is $1\bmod4$. An exterior site would still beat or lose to the entire restricted parent, placing a triangle in one of its neighborhoods. That contradicts local transitivity. Thus **every optimal circular realization has exactly eight sites**. [All-order distance at 63](../septuple_two_edit_growth_20261202/ENTROPY.md) · [Two-chord congruence](../septuple_two_edit_growth_20261202/CHORDS.md)

Test each unordered pair of distinct arcs of $A$, retaining the pairs whose reversal gives a circular tournament. The two rows below are exhaustive, and converse gives the other core. The two one-edit heights are measured from the landing $A$ by reversing $e$ alone or $f$ alone.

| First pair $e$ | Second pair $f$ | Circular parent height | $H(A^e)$ | $H(A^f)$ |
|---|---|---:|---:|---:|
| $(2,4)$ | $(3,4)$ | 65 | 69 | 61 |
| $(4,6)$ | $(4,7)$ | 95 | 73 | 87 |

Both edits meet at site 4. In fact 4 is the unique vertex with circular deletion from $A$, and deleting it gives the transitive order $0,1,2,3,6,7,5$. In that order its outgoing word is $1100110$. The two circular parents have prefix words $1111110$ and $1100000$, respectively. The second parent therefore has two strictly decreasing optimal paths to 63. The first parent has an intermediate height outside the interval $[63,65]$ in either order. None of the 526 nontransitive deletion types appears at this shared edited vertex.

## The operation behind the scalar step

An induced subtournament of a padded 63 owner has the same height as its intersection with the core when that intersection is nonempty. If it meets only exterior vertices it is transitive. Computing all $2^8-1$ nonempty intersections therefore gives the **whole induced height spectrum at every order**:
$$
 \{1,3,5,9,11,15,17,19,23,25,33,37,63\}.
$$
In particular a height-31 tournament can never grow into a height-63 tournament by vertex births alone, even through arbitrarily many intermediate heights.

For a single reversed arc meeting the padding, the core stays intact and induced-path monotonicity gives height at least 63. An arc internal to the core leaves the prefix and suffix intact. None of its 28 internal reversals yields 31. Two reversals suffice: start with $A$ reversed at $(1,2)$ and $(5,7)$, whose height is 31. Restoring the first arc gives 37, restoring the second first gives 53, and both orders end at 63.

The next scalar step behaves differently. On the displayed core, two elementary flips give 127, at $(1,6)$ or $(2,5)$. There is exactly one vertex birth giving 127, with newborn outgoing mask 232. None of these three outputs reaches 255 by one further flip or one birth. The restart census concerns the two minimal 63 cores, allowing converse. The induced-height and two-edit conclusions above cover arbitrary padding.

**No nested $63,127,255$ chain at any orders.** Suppose three tournaments of these heights are successive induced subtournaments, allowing any number of vertices between levels. Height 127 is prime, so its tournament has exactly one nontrivial strong component. That component contains the eight-site strong core of its 63 predecessor. Its order is at most ten by Busch's bound $5^{(n-1)/3}$, and it strictly extends that eight-site core. The only strong extension of the fixed core with height 127 on nine sites is the one with mask 232. On ten sites there are none. To see exhaustion on ten, append any first site, keeping each attachment with height at most 127. There are eleven such masks, including transitive end attachments. Append a second site with every possible incidence vector and check the final height and strong connectivity.

In the 255 tournament, the component containing that strong nine-site board has height at least 127. Each proper divisor of 255 is at most 85, so the component has height 255. Its order is at most eleven by the same bound. Its order-nine subset already has height 127. Test all one- and two-site attachments to that subset, retaining all eleven possible first attachments of height at most 255 for the second stage. There is no strong hit at either order. Converse preserves the conclusions throughout. This proves the nesting obstruction even with arbitrary padding or intervening births. Yet the same 63 core reaches 255 *directly* by appending one vertex with mask 245. Thus each of the heights 127 and 255 occurs one birth above that core, while those two extensions cannot lie on a single birth-only trajectory.

## Two marked contacts for every Mersenne exponent

Take a transitive chain of $n$ sites numbered $0,\ldots,n-1$ plus an apex. Write $q_i=1$ when the apex beats site $i$. Every directed odd cycle contains the apex, so a cycle packing consists of at most one cycle. To form one, take its first and last chain sites $i<j$, requiring $q_i=1,q_j=0$, and choose an even number of the $j-i-1$ interior sites. Their order is forced. By the odd-cycle formula,
$$
 H(q)=1+2\sum_{i<j}q_i(1-q_j)\,2^{\max(0,j-i-2)} .
$$
[Odd-cycle formula, THM-002](../../../01-canon/theorems/THM-002-ocf.md)

Start from the minimum circular triangle inflation, $q=10^{n-1}$, of height $2^{n-1}+1$. For $2\le j\le n-2$, turning on bit $j$ gains all pairs starting there and loses the pair $(0,j)$. The height change is
$$
 D_j=2^{n-1-j}-2^{j-1}.
$$
For two such sites $x<y$ let $d=y-x$. The joint change is $D_x+D_y-2^{\max(1,d-1)}$, since the two newly active sites cannot contribute the pair $(x,y)$. Thus the final height is $2^{n-1}-1$ exactly when
$$
 (1+2^d)(2^{n-1-y}-2^{x-1})=2^{\max(1,d-1)}-2 .
$$
The right side lies between zero and $2^d$, strictly below the positive divisor $1+2^d$. Both sides must vanish. This forces **$x+y=n$ and $y-x\in\{1,2\}$**. Conversely these conditions suffice. They specify exactly one unordered interior address at every $n\ge5$. The individual changes cancel by reflection, and the overlap between the two changes contributes exactly $-2$. This identifies the unique two-contact realization within the specified interior pairs on this fixed parent. Other starting tournaments or other sets of editable arcs can have different addresses. At $n=7$ this gives the 65-to-63 row above, up to converse and relabelling. Its alternating one- and two-position separations recover the central $11$ and $101$ words of the two inherited palindromic Mersenne constructions. [Earlier physical three-port Mersenne clocks](../../../session197/palindrome-mersenne-clocks/PROOF.md)

For a hypothetical degree-57 Moore graph, its branch-deleted positive Gram panel has denominator $8^2-1=63$. More generally, in the integer-root diameter-two Moore rows with nonzero branch spaces, the corresponding denominator is $s^2-1$, where the positive odd root parameter $t=2s-1$ must divide 15. Such a denominator is Mersenne exactly when $s$ is a power of two. Among the feasible nontrivial rows this gives the Petersen value $s=2$ and the unresolved degree-57 value $s=8$. The tournament construction specifies what the same integer counts at $s=8$: one empty odd-cycle packing and two colors for each of 31 odd cycles through a single apex. It supplies no branch matching permutations for a Moore graph. [Branch denominator and parameter test](../moore_berggren_fusion_frames_63_20261202/README.md)

Run `python3 -B deletions_check.py` from this packet. It uses the inherited downset recurrence, tests the 378 pairs of arcs of the eight-site core, enumerates all induced subtournaments, all one-step restarts and both bounded strong-extension tests, and compares the weighted inversion formula with subset DP on all chain words of lengths two through seven. It also tests every allowed pair in the Mersenne seam through chain length 34. The uniqueness assertion follows at all lengths from the displayed integer equation.
