# Three independent arc corrections at the exponent-61 rooted target

**PROVED with an explicit labeled witness.** For every odd exponent \(p\ge3\), there are eight strong tournaments on a common vertex set with a common root, indexed by \(S\subseteq\{0,1,2\}\). Each has exactly
\[
                 E_p-1+2|S|
\]
Hamiltonian paths starting at its root, and exactly this many directed Hamiltonian cycles up to rotation. Changing one bit reverses one physical arc. At exponent 61 the construction uses **125 vertices**. The three arcs share a reader vertex, so all three are independent under *these* counts even though sharing an endpoint forces a nonzero second difference for the ordinary path count. [Ordinary path contraction theorem](CONTRACTION.md)

Use the [previous one-switch rooted gate](../chanpak_strong_receiver_collatz_20261129/ROOTED.md). On a base \(B\) add two vertices \(x,v\) with \(B\to x\to v\) and let \(v\) beat precisely the set \(M\subseteq B\). Every Hamilton path starting at \(x\) begins \(x,v,i\) for an \(i\in M\), and every such path ends in \(B\), whence it closes to a cycle. Cutting at \(x\) is the inverse. The two counts are therefore both \(\sum_{i\in M}s_i(B)\), where \(s_i\) is the number of Hamilton paths starting at \(i\).

## A binary selector at all odd exponents

Use a four-site tail with outgoing row masks \((2,12,9,1)\), choosing its last site \(a=3\) as entrance. In front put a transitive prefix \(0\to1\to\cdots\to l-1\), with all its arcs directed forward and \(l\ge2\). All prefix vertices beat all tail vertices except for the arc \(a\to0\).

The tail's starting multiplicities in this base are \((2,2,2,3)\). A path starting at a tail vertex must take a nonempty tail segment ending at \(a\), enter the prefix at 0, and follow it in full increasing order. After reaching its last vertex, the path must cover the remaining tail. Enumerating the possible tail segments gives the four weights; the same count is obtained by direct subset dynamic programming with one prefix vertex. In that case the return from 0 to the remaining tail cannot be obstructed because \(a\) has already been used.

The prefix starting weights are precisely
\[
              5,\quad 9\cdot 2^{l-2},\ 9\cdot 2^{l-3},\ \ldots,\ 9 .
\]
Indeed a path starting at 0 must use the full prefix before entering the tail, where there are five orders. A path starting at \(i>0\) must enter the tail before it can reach 0. Its initial prefix run starts with \(i\) and may use any subset of \(i+1,\ldots,l-1\), in increasing order. It then enters the tail and uses a nonempty segment ending at \(a\), returns through 0, uses the remaining prefix in increasing order, and finishes on the unused tail. There are nine tail choices in total, obtained by summing the four tail starting weights. Every such choice is legal, including when the last remaining prefix site is 0, since the seam's only forbidden next vertex is the already used \(a\). This gives the formula.

With the three weight-two sites reserved, the exact positive lower targets of this binary family, as \(l\) varies, are precisely the integers congruent to \(0,3,5,8\pmod9\). Write a target as \(9q+s\), with \(s\in\{0,3,5,8\}\). The bits of \(q\) select prefix contacts, and \(s\) determines whether to include the weight-five and weight-three sites. For \(x=2^{p-1}\) and odd \(p\), \(E_p-1=(x-1)(2x+1)\). Both factors are multiples of three. Thus every odd exponent \(p\ge3\) uses \(s=0\), independent of the primality of \(2^p-1\).

At 61, \((E_{61}-1)/9\) has 118 bits, so take \(l=119\). With vertex zero at the least significant bit the exact lower contact mask is \(\mathtt{71c71c71c71c71c38e38e38e38e38e}_{16}\). The eight corners include the subset \(S\) of contacts 119, 120 and 121. Their common root is 123, and the reversed arcs all have reader 124 as their other endpoint. The [labeled construction and certificate](rooted_cube.py) checks each of the twelve physical edges.

## A second selector with bounded gaps for arbitrary targets

Another prefix keeps the same three switches and supplies a different set of bottom counts. On ordered prefix vertices \(0,\ldots,l-1\) every nonadjacent pair points forward and each consecutive pair points backward. All prefix sites beat all tail sites except for \(a\to l-1\). The tail's four starting weights stay \((2,2,2,3)\) by the same argument, with its unique forced prefix traversal now descending.

Let \(p_j\) be the ordinary total of the resulting base with \(j\) prefix vertices. The original prefix deletion argument gives \(p_0=5,p_1=13,p_2=23\), then \(p_j=p_{j-1}+p_{j-2}+p_{j-3}\). For \(l\ge2\) the start weights, in the actual vertex order, are
\[
 \left(9+\sum_{j=0}^{l-3}p_j,\quad p_{l-2},p_{l-3},\ldots,p_0,\quad 2,2,2,3\right).
\]
A start at prefix index \(i>0\) forces the descending segment to zero, then allows any path in the remaining base. A start at zero allows all paths on the shorter base except those starting at its first prefix vertex. These give the displayed formula by induction. The small totals and initial four tail weights are independently checked by vertex-subset dynamic programming in the [certificate](rooted_cube.py).

At \(l=136\) take the contact mask
\[
 M_0=\mathtt{8cd236a3036a32d4a9281a46a9684c40b4a}_{16},
\]
with vertex zero at the least significant bit. This chooses the weight-three tail site and excludes the first prefix site and all three reserved tail contacts. A greedy descending selection from \(p_{134},\ldots,p_0\) gives the remainder \(E_{61}-1-3\) exactly. The root is 140, the reader is 141, and \(M_S=M_0\cup\{136+j:j\in S\}\). The module identity proves the asserted counts at all eight corners. Every corner has a spanning cycle, so every tournament is strong.

For exponents \(p=3,5,7,13,17,19,31,61,89,107\) the same four-site tail admits the exact bottom \(E_p-1\), at respective total orders \(9,14,19,32,42,46,73,142,205,246\). These are witness orders for this selector. The case \(p=3\) already gives a rooted/cycle cube at nine sites, with bottom 27. Separating the choices by their first and weight-three tail bits, then trying the greedy expansion of the remaining target in the prefix, suffices in all ten cases.

## Which integers can occur on a strong cube?

**PROVED.** Every integer \(h\ge7\) occurs at some corner of such a rooted/cycle cube of order \(O(1+\log h)\), with three fixed physical arcs of equal gain two. Every integer \(h\ge5\) lies within two of a *bottom* of a strong cube. The first claim lets the position of \(h\) in the cube vary; at \(E_{61}-1\) the preceding witness places it at the bottom.

Let \(D\) be the set of finite sums of distinct \(p_i\). Starting digits can always be chosen with no three consecutive ones: replace the highest triple 111 by a one in the empty next position, using the recurrence. This lowers the number of digits selected and terminates. For words on the first \(j\) positions with no 111, the disjoint increasing blocks of values start with high digits \(0,10,110\), leaving \(j-1,j-2,j-3\) free low positions, respectively. To check that the blocks are ordered, write \(M_j\) for the maximum on the first \(j\) positions. The claimed order and the formula \(M_j=p_{j-1}+p_{j-2}+M_{j-3}\) follow by induction: the gap from the end of the first block to the second is \(p_{j-1}-M_{j-1}\), and from the end of the second block to the third is \(p_{j-2}-M_{j-2}\). They are positive, since \(p_j-M_j=p_{j-3}-M_{j-3}\), with first values \(5,8,5\) for \(j=0,1,2\). Thus every gap of \(D\) is either five or eight. Both occur already below 14.

Without using the exceptional first prefix vertex, the possible cube bottoms include \(D\) and \(D+3\). Choosing a long enough prefix provides every specified finite sum. The optional three subdivides each gap of \(D\) into either \(3+2\) or \(3+5\). In particular every integer at least five is within two of a positive bottom. From a given \(s\in D\), the two choices of bottom and the four height levels together realize offsets \(0,2,3,4,5,6,7,9\). For any \(h\ge7\), take the largest \(s\in D\) with \(s\le h\); it is at least five. The only missing offset below the next element is one. If \(h=s+1\), using the predecessor of \(s\) instead gives offset six or nine. That predecessor is positive here since \(s=5\) would give \(h=6\). The resulting cube is strong. The recurrence grows exponentially, so only logarithmically many prefix positions are needed.

## Ordinary path counts on the two explicit exponent-61 cubes

**FINITE-EXACT.** On the 142-site tribonacci construction, the ordinary Hamilton path count at the lower corner is
154395100915560328551760877459463576289286474180574426158771.
Every one of the twelve upward switches **decreases** this ordinary count, even though each adds exactly two spanning cycles. The three ordinary gains at the bottom are already negative, all three mixed second differences are strictly negative, and the mixed third difference vanishes. The latter vanishing holds in every order because a single Hamilton path cannot traverse three distinct arcs at the same vertex. Pairwise strict curvature follows from the [incident-arc bound](CONTRACTION.md). Thus the failure of the independent ordinary corrections can be seen in the sign of every actual edge.

The [eight exact counts and differences](ordinary_cube.py) use the earlier [positive two-path transfer](../chanpak_strong_receiver_collatz_20261129/UNROOT.md) with the new four-site tail and entrance 3. The script also compares that transfer to direct vertex-subset enumeration at small widths. Run `python3 -B ordinary_cube.py` in this directory.

On the 125-site binary construction the ordinary count at the lower corner is 13880254251150982155207121602073193520399781611175135578709. All three bottom gains and all three mixed pair differences are again negative; the third difference is zero. Thus all twelve ordinary count changes have negative sign also in the smaller construction.

For this second calculation remove the increasing interval of 118 sites, leaving seven exterior vertices. Fix their order. In each gap choose whether to use a nonempty increasing portion of the interval; exterior arcs decide which choices are legal. For the two gaps incident to the reader, its contact bit at the first or last used site must have the appropriate value. Assign each interval vertex in increasing order to a labeled occupied gap, tracking nonemptiness and the last required reader bit. This counts all Hamilton orders once. It yields the eight absolute values without enumerating subsets of 125 vertices. [Seven-vertex exterior computation](marked_interval.py)
