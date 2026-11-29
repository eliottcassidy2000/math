# A physical flip for every prescribed pair of rooted path counts two apart

**PROVED.** For every integer \(h\ge1\) there are two strongly connected tournaments on the same labeled vertices, differing on one arc, with exactly \(h,h+2\) Hamiltonian paths starting at the same specified vertex \(x\). Their ordinary directed Hamiltonian **cycle** counts (up to rotation) are also exactly \(h,h+2\). The order can be chosen \(O(1+\log h)\). This construction reaches the exponent-61 endpoints under both these observables.

At \(h=2^{60}(2^{61}-1)-1\) the witness has **141 vertices**, root 139, and changes the arc on \(\{137,140\}\). Its two rooted counts are

\[
 2658455991569831744654692615953842175,\qquad
 2658455991569831744654692615953842177 .
\]

Cutting each spanning cycle at each of the 141 vertices gives 141 different ordinary paths per cycle. A tournament with this many spanning cycles already has substantially more than \(E_{61}+1\) ordinary paths. [Executable labeled witness](rooted_crossing.py)

## A gate reads starting multiplicities

Take any nonempty tournament \(B\), append vertices \(x,v\), and orient \(B\to x\to v\). Let \(v\) beat precisely the set \(M\subseteq B\). If \(s_i(B)\) counts full paths starting at \(i\), the full paths starting at \(x\) number \(\sum_{i\in M}s_i(B)\). Such a path must start \(x,v,i\). Its remaining order is exactly a Hamilton path on \(B\) starting at \(i\), and its last vertex beats \(x\). Thus these rooted paths and all spanning cycles are in bijection. Including one more index in \(M\) changes precisely one physical arc. We need one index of weight two and enough other starting weights to represent any prescribed lower target.

Let \(A_l\) be the ordered tournament on \(0,\dots,l-1\) in which every nonadjacent pair points forward and every consecutive pair points backwards. After \(A_l\) place a fixed four-site tail \(T\) with outgoing masks \((2,8,3,5)\) in its own labels. Initially all prefix vertices beat the tail. Reverse the single edge between the last prefix vertex and tail site \(a=1\). Write \(B_l\) for the resulting tournament and \(p_l=H(B_l)\), allowing \(B_0=T\).

For a path starting at a tail site \(i\) with \(l\ge1\), passage into the prefix is compulsory and has exactly one entrance, from \(a\) to \(l-1\). All prefix vertices then occur in descending order. If the path left them early it could never enter again. Hence the starting weight is independent of \(l\) and equals
\[
 t_i=\sum_{\{a,i\}\subseteq S\subseteq T}P_{i,a}(T[S])\,H(T-S),
\]
where \(P_{i,a}\) counts paths with both endpoints prescribed, the empty path has count one, and the singleton counts for \(i=a\). With \(l=1\) the only forbidden return from the prefix is to the already used \(a\). Enumeration of the four tail vertices gives \((t_0,t_1,t_2,t_3)=(1,1,2,3)\). Their sum is seven. Reserve tail vertex 2 for the physical flip.

For a path starting at prefix index \(i\ge1\), the segment \(i,i-1,\ldots,0\) is forced. Any earlier jump to the right would strand the smaller unused indices behind a cut whose sole backward arc passes through an already visited vertex. From zero the path can enter any remaining site. Its weight is \(p_{l-1-i}\). For \(l\ge2\), starting at zero instead allows every path of \(B_{l-1}\) except one starting at the first remaining prefix vertex. Therefore the weight there is \(7+\sum_{j=0}^{l-3}p_j\). The initial totals are \(p_0=5,p_1=11,p_2=19\). Summing the weights yields \(p_l=p_{l-1}+p_{l-2}+p_{l-3}\) for \(l\ge3\).

## The no-gap selector

After reserving the weight two, the remaining tail weights \(1,1,3\) give all sums from zero through five. Insert the available weights \(p_0,p_1,\ldots,p_{l-2}\) successively. The first two are 5 and 11. Each is at most one plus the preceding total, as is \(p_2=19\). Every later term is the sum of three earlier terms. Finally the remaining first-prefix weight \(7+\sum_{j=0}^{l-3}p_j\) is at most one plus \(5+\sum_{j=0}^{l-2}p_j\). Each insertion extends a consecutive interval of subset sums. Every lower count from 1 to \(p_l-2\) can therefore be selected with the switch absent. Turning it on adds two. Positive cycle count implies strong connectivity. The recurrence gives exponential growth and the stated order bound.

The script chooses the first \(l\ge2\) with \(p_l-2\ge h\). For \(E_{61}-1\) it gives \(l=135\), with contact mask \(\mathtt{48684ca4344890064aad49884d295050cd7}\) in hexadecimal. In the second graph set bit 137 of that mask. Run `python3 -B rooted_crossing.py` here. It constructs both full row lists, checks the common root and the changed arc, and compares the formula with direct subset enumeration at small orders.
