# The rank-four flag collision has a four-weight family, with 42 sharp inside it

The [Hadamard–Gauss pair](slack_seminar_rank_four_all_unmarked_deletion_decks_collision_20261210.md) agrees on **all ordered deletion histories**, and Euler's affine transformation of multiplicities gives an infinite family. The flag invariance actually allows the four weights to vary independently subject to explicit integrality and nonnegativity. This yields instances outside the two-parameter family. The smallest nonisomorphic instance in this entire colored model still has 42 sites: at 39 sites a weight merge forces the two charts to be equivalent. This is not a claim about the minimum of all rank-four collisions.

## The four-color family

The color classes \(a,b,c,d\) of the fifteen nonzero codeword labels are
\[
\begin{array}{c|cccc}
 &a&b&c&d\\
 A&5,11,14,15&6,7,10,13&1,2,3&4,8,9,12\\
 B&5,11,14,15&7,9,10,13&1,2,3&4,6,8,12 .
\end{array}
\]
The displayed source evaluates the all-flag ledger for distinct numeric values \((18,22,24,26)\). Since these are distinct, this is exactly equality of **symbolic** color-composition flags: recover every color count by reading its assigned weight. Therefore assigning any new four weights gives equal flag ledgers. When the assignment is realized by nonnegative integral column multiplicities, the first label on a history has multiplicity \(M(V)\) as in the original flag proof; that number is determined by the ledger on \(V^\perp\) and total length. All ordered histories continue to agree.

For codeword weight function \(w_v\), use the inverse binary transform
\[
 m_u=-\frac18\sum_{v\ne0} w_v(-1)^{u\cdot v},\qquad
 n=\sum_{u\ne0}m_u=\frac{4a+4b+3c+4d}{8}.
\]
A non-affine example is \((a,b,c,d)=(30,34,40,42)\), of length 68. Its two nonnegative column lists are
\[
 (2,0,3,1,7,5,8,3,5,9,4,4,6,6,5),\quad
 (0,2,3,3,7,5,6,1,5,9,6,4,8,4,5).
\]
The three equally spaced weight values on \(a,b,d\) in the original have become unequally spaced; this cannot arise from uniform replication and adding a common simplex block.

## Exact feasible parameter region and the 39-to-42 obstruction

For both charts the distinct multiplicity expressions from the inverse transform are:
- \(c/8\);
- \((2a+c-2b)/8\) and its ordered permutations among \(a,b,d\);
- \((2a+2b-3c)/8\) and its three pair variants among \(a,b,d\);
- \((2a+2b+c-4d)/8\) and its three choices for the distinguished third weight among \(a,b,d\).

They are all nonnegative integers exactly when \(c=8h\), \(a,b,d\) share the same even residue \(2r\) mod 4, and the following conditions hold. Write \(a,b,d\) in increasing order as \(2r+4x,2r+4y,2r+4z\), with \(r\in\{0,1\}\). Then
\[
 h\ge0,\qquad h\ge 2z-x-y,\qquad x+y\ge3h-r.
\]
The strongest inequality of the fourth family gives the second condition, which also implies the pair-difference inequalities of the second family. The third family reduces to the sum of the two smallest. To obtain a distinct-site dependency code, require all four original weights at least four.

If any two color weights merge, the two colorings become equivalent. The maps on the four standard basis vectors giving the equivalences are:
\[
\begin{array}{c|cccccc}
\text{merged pair}&ab&ac&ad&bc&bd&cd\\
\text{basis images}&(2,1,8,4)&(14,5,12,8)&(3,1,8,6)&
(10,13,4,12)&(1,2,4,8)&(4,8,1,2).
\end{array}
\]
Each is verified on the fifteen labels in the color table. For all four weights distinct, equivalence is impossible because it would be exactly the excluded color-preserving map of the original pair.

Thus any genuine collision has \(x<y<z\), which forces \(h\ge3\). Since \(z\ge(x+y+3)/2\) and \(x+y\ge3h-r\),
\[
 n=3h+3r+2(x+y+z)\ \ge\ 12h+3.
\]
For \(h\ge4\) this gives \(n\ge51\). If \(h=3\), the first inequality forces \(x,y,z\) consecutive. For either \(r\), the smallest allowable \(x+y\) is the odd integer 9, giving \(x,y,z=4,5,6\). For \(r=0\) this is length **39**, but \(c=24\) merges with the largest of \(a,b,d\), so the charts are equivalent. For \(r=1\) it is length **42**, with all four weights distinct; this is the original example. The next consecutive triple with \(r=0\) already costs length 45. Hence 42 is sharp within the symbolic flag family.
