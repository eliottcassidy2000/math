# A physical odd-sheet square-sum cover, and what the tournament cube can select

This joins the [23 three-port square-sum gate](square_sum_23_theta_nested_f1_projective_gate_20261208.md), the [ternary Moore-cover grammar](nested_bucket_ternary_moore_cover_berggren_20261208.md), the [projective three-flag cover](moore_cover_projective_flag_8910_20261208/README.md), the [cubic tournament return](four_vertex_cubic_returns_and_even_tetrahedron_20261209.md), and the [one-arc 23 fork](chanpak_single_arc_offset_fork_20261205/README.md).

The consecutive-prefix existence question already has a solution: [Gerbicz's construction](https://mersenneforum.org/showthread.php?p=477787), as described in the [Berlekamp–Guy appendix](https://arxiv.org/abs/2002.03705), gives a square-sum Hamiltonian path on \([1,n]\) for \(n\ge25\), and a cycle for \(n\ge32\). Our question here is a different, exact covering recursion on actual square-sum labels. It does not give a new proof on consecutive prefixes.

## 1. Any odd square-sum cycle has an actual connected odd-sheet lift

Let \((x_0,\ldots,x_{m-1})\) be a simple cycle of odd length, with distinct positive integer labels and each adjacent sum square. Choose one seam whose sum is \(s^2\). Fix any odd sheet number \(r=2k+1\ge3\). Choose an integer \(N>4(r-1)s^2\), and put
\[
A=(N^2+1)^2,\qquad d=4s^2N(N^2-1),\qquad
x_{i,j}=Ax_i+(j-k)d,\quad 0\le j<r.
\]
There are no collisions and all labels are positive, since \((r-1)d<A\). The latter follows from \(4(r-1)s^2N^3<N^4<A\).

On ordinary base edges pair sheet \(j\) with \(Rj=2k-j\). Their labels sum to \(A(x_i+x_{i+1})\), a square. At the distinguished edge instead use \(RS\), where
\[
S=(0\,1)(2\,3)\cdots(2k-2\,\,2k-1).
\]
The possible offset sums on that edge are \(0,\pm d\). All three possibilities are legal because
\[
A s^2\pm d=s^2(N^2-1\pm2N)^2.
\]
Thus the seam is a tunable version of the inherited three-square gap \(1,25,49\), inside a region narrow enough not to overlap fiber labels.

Start the circuit at the seam. The \(m-1\) ordinary reflections cancel since \(m\) is odd. The remaining lap permutation is \(RS\), the \(r\)-cycle with successive labels
\[
0,\,2k-1,\,2,\,2k-3,\,4,\,\ldots,\,2k,\,0 .
\]
So the designated edges form one simple cycle of length \(rm\), not \(r\) separate cycles. Additional edges in the ambient square-sum graph need not be absent. This is a genuine cover of the selected cycle, not a cover of the ambient prefix.

For \(r=3\), iterate to obtain an infinite arithmetic tower of connected ternary covers, each a degree-two Moore graph **on its selected edges**. The actual digit law is a mixed-radix no-carry law: the parent \(x_i\) is the nearest integer to \(x_{i,j}/A\) and then the residual gives \(j\). This is a reversible Ferrers-column address, not a Zeckendorf identity. Starting with the [pentagon born at 15](square_sum_23_theta_nested_f1_projective_gate_20261208.md), \((1,3,6,10,15)\), choose its 1–3 seam (\(s=2\)). For \(r=3,N=33\) one obtains \(A=1188100,d=574464\), giving a checked 15-cycle; for \(r=5,N=65\) a checked 25-cycle on a sparse label set. The simple ternary prefix recipe \(\{3x-1,3x,3x+1\}\) cannot do this: on an edge with sum \(s^2\) all candidate sums lie in \(3s^2+[-2,2]\), a window containing at most one square for \(s\ge2\). If a full matching used just one sum, averaging its three offsets would force that sum to be \(3s^2\), not a square. The arithmetic seam and the sparse square radix are essential to this proof.

The surrounding dynamics should be typed by what is being covered. Multiplication by a fixed unit on an odd modular table gives a permutation, and each of its odd cycles is a degree-two Moore cycle after forgetting orientation; the entire table is not such a graph. A selected Collatz cycle has the same underlying statement, but its legal incoming arcs branch and its actual parity conditions are not supplied by cycle covering. The Berggren tree has one parent and three children at internal nodes, whereas these covered cycles have degree two at each level and three children only in the fibers. These are distinct realizations of the address grammar.

At three sheets, \(R\) and \(S\) are two different transpositions of the three live labels, exactly the two involutions on the three nonzero vectors of \(\mathbb F_2^2\). Their product fixes the omitted zero if one uses a four-label chart. The “field with one element” reading here is the underlying finite-set incidence and permutation, not a literal field operation. At five sheets, \(R\) and \(S\) are even double transpositions; their product acts on the ten two-subsets of the five labels. It preserves disjointness, so this **same labelled 5-cycle is a symmetry of the Petersen graph** \(KG(5,2)\); adjacent and diagonal pairs are the two five-orbits, joined by a matching. The lift itself is still degree two, while the two-subset graph is cubic. Since the construction works also at 7, 9, and every odd degree, it has no Fermat-prime restriction. In particular the roles of a spherical/Euclidean polygon, a Pollock summand, and an odd sheet count are not interchangeable.

## 2. The absolute selector remains missing, but the cube can program every cubic response

Keep the triad of marked arcs along the four-vertex path \(v_0v_1v_2v_3\) from the cubic note. Add an external transitive chain \(y_1,\ldots,y_k\) oriented from low to high index. Set \(y_i\to v_0\) for every \(i\); choose freely whether \(v_3\to y_i\); all other comparisons can be completed arbitrarily. Reverse returns from \(v_0\) are impossible. Positive returns starting at a selected \(y_i\) have any even number of later sites, since the internal list must have odd size in total. Their unused-vertex tournament is transitive. Thus the entirely physical eight-board contrast is
\[
 C=2\left(\sum_{i<k}[v_3\to y_i]\,2^{k-i-1}+[v_3\to y_k]\right).
\]
Exclude the last selector to obtain the ordinary unique binary address of any prescribed \(C/2\ge0\) in \(O(\log(2+C))\) vertices. This is a direct, no-search programming of the *third interaction* on the rooted atom. It is not a programming of the eight heights or of an absolute center, and is distinct from the archive's [arbitrary one-arc gaps](unit_shields_wheel_followup_20261116/apex/PROGRAM.md).

### All four-vertex one-module transfers and the forced extra visit

Write \(u=H(B)\) and \(c_2\) for the number of ordered nonempty two-path covers of the inserted tournament \(B\). Inflating one of the four vertices into \(B\) produces \(h\,u+a\,c_2\). A third visit would require at least two exterior vertices for each of two excursions, but there are only three. For chord-bit order \((02,13,03)\), with the first chord the low bit, the table is:

| mask as integer | \(h\) | \(a\) for inflating sites \(0,1,2,3\) |
|---:|---:|:---|
|0|1|0,0,0,0|
|1|3|1,1,1,0|
|2|3|0,1,1,1|
|3|5|2,3,3,2|
|4|5|3,2,2,3|
|5|5|3,3,2,2|
|6|5|2,2,3,3|
|7|5|2,3,3,2|

The table can be replayed by substituting a transitive pair: its \(u=1,c_2=2\), so \(a=(H_{\rm pair}-h)/2\), with both H's counted by the standard subset and last-vertex recurrence. It isolates the difference between multiplying an ordinal join by 3 or 5 and multiplying inside a strong seam. In the strong four-vertex atom the \(5u\) term is **always** accompanied by \(2c_2\) or \(3c_2\), with \(c_2\ge2^{|B|}-2\). This is not negligible. For transitive \(B\) of size \(n\), the strong branches yield \(2^{n+1}+1\) and \(3\cdot2^n-1\), including all Fermat-number counts on the first branch when \(n+1\) is a power of two, irrespective of their primality. The remaining Chan–Pak problem is to fix the *absolute* target while keeping enough endpoint and visit data to cancel the extra terms; neither the square-sum cover nor the programmable signed contrast provides that selector by itself.
