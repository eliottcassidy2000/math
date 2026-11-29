# Transporting a pentagon across a shared square

**PROVED.** The five-vertex metagraph has a black complement line between the classes of heights 11 and 13. There is also a *physical one-arc reversal* between those two classes. It has precisely one shared directed square. Its remaining three vertices form a directed triangle. This triangle permits two independent binary flank words of arbitrary lengths: at every choice of words the gain stays two. Across the entire length-refined odd-cycle packing polynomial, the difference stays **one pentagon**.

## The five sites

Take \(K=(0\to1\to2\to0)\). Add two ports \(a,b\), with \(a\) beating just 0 in \(K\) and \(b\) beating just 1. Start with \(a\to b\). The common directed square is \(a\to0\to b\to1\to a\). The two ports see vertex 2 alike. The arc reversal takes the Hamiltonian-path count from 11 to 13.

A directed cycle here means a cyclically ordered directed word modulo rotation. A directed cycle using the marked arc is specified by a nonempty directed path through some outside sites, from an out-neighbor of the second port to an in-neighbor of the first. For the triangle the changed cycles are as follows; words in the middle column follow the arc \(a\to b\), and those at right follow \(b\to a\).

| Exterior path length in sites | Before | After |
|---|---|---|
| 1 | \(1\) | \(0\) |
| 2 | \(1,2\) | none |
| 3 | none | \(0,1,2\) |

The table gives changes \(0,-1,+1\) in directed cycle lengths \(3,4,5\). Odd-cycle packings gain exactly one pentagon. There are four directed triangles and one pentagon before the flip and four triangles and two pentagons afterward; none can be packed together on five sites. Evaluating the packing polynomial at 2 gives the two stated heights. [Odd-cycle expansion, Grinberg and Stanley](https://arxiv.org/abs/2307.05569)

## A general rule for putting modules around the same physical arc

For a tournament \(T\) let \(F_T(\mathbf z)\) enumerate sets of pairwise vertex-disjoint directed odd cycles, with weight \(z_j\) per cycle of length \(j\), including the empty set. Write the exterior to a marked pair as an ordinal sum \(K_1\Rightarrow\cdots\Rightarrow K_t\). The blocks can have arbitrary internal orientations. Assume that on each orbit of \(\operatorname{Aut}(K_i)\) the two ports beat the same **number** of sites. Their individual neighbor sets may differ. For each block let \(D_i\) be the after-minus-before packing polynomial when just the two ports and \(K_i\) are retained. For the whole tournament the identity is
\[
               D=\sum_{i=1}^t D_i\prod_{j\ne i}F_{K_j}.
\]

Every packing that can change contains a single cycle using the marked arc. The other cycles lie entirely in individual exterior blocks. After choosing them, the changed cycle uses a remaining nonempty directed path with first site \(p\) and last site \(q\), moving monotonically through the blocks. If \(A_v,B_v\) are the two outgoing bits, the signed multiplicity of this path in the change is
\[
                      A_p(1-B_q)-B_p(1-A_q).
\]
If the endpoints lie in one block, the whole path lies there, giving the indicated summand. For distinct endpoint blocks, average the expression over their automorphism groups independently, acting on the path fragments and on the chosen exterior packings together. At \(p\) the averages of \(A_p,B_p\) agree, and at \(q\) the averages of \(1-A_q,1-B_q\) agree. The two products cancel. Cycle lengths, disjointness and all packing weights survive these actions. This proves the polynomial identity, including the cases of singleton blocks and empty flanks.

For integer path counts set \(h_i=H(K_i)\) and \(d_i=D_i(2,2,\ldots)/2\). Then
\[
                    \Delta H/2=\sum_i d_i\prod_{j\ne i}h_j.
\]
Consequently a physical gain \(+2\) requires the \(h_i\) to be pairwise coprime and \(d_i\prod_{j\ne i}h_j\equiv1\pmod{h_i}\) for each block. For pairwise coprime heights these congruences decide the gain modulo \(\prod h_i\); the displayed integer sum decides the exact gain. One can take any block on which the two masks agree as a whole even if its automorphism group is trivial.

**Triangle flanks.** Give the marked triangle any two flank tournaments \(L,R\) with \(L\Rightarrow K\Rightarrow R\). Make the two ports agree at every flank site, with otherwise arbitrary bits. The triangle rotation makes its two single-neighbor masks equinumerous on its orbit, so
\[
                   F_{\rm after}-F_{\rm before}=z_5 F_LF_R,
                   \qquad \Delta H=2H(L)H(R).
\]
The gain is two exactly when both flanks are transitive, allowing an empty flank. Thus every binary word on the left and every binary word on the right are legal simultaneously. This includes the reflected choice \(s,\overline{s^{\rm rev}}\), while freeing the second word preserves the signed count exactly. A nontransitive flank can force the gain to grow even when the shared square itself is untouched. Each pair of all-transitive flanks still has exactly one shared directed square with the marked arc as diagonal.

**Even versus odd packings.** Let \(\widehat F\) record disjoint directed cycles of *all* lengths, with a separate variable \(z_j\) for each length. The module identity holds verbatim: its cancellation pairs contributions at exactly the same lengths. On the bare triangle seed the table gives \(\widehat D=z_5-z_4\); the five sites cannot contain two disjoint cycles. Consequently the full packing identity on arbitrary flanks is
\[
 \widehat F_{\rm after}-\widehat F_{\rm before}
          =(z_5-z_4)\widehat F_L\widehat F_R.
\]
Thus at each fixed **number** of directed cycles, the before and after counts of disjoint packings are equal if lengths are forgotten. Keeping lengths identifies the precise change from a square to a pentagon. The odd-cycle specialization sets \(z_4=0\) and retains the pentagon. The lost square used the reversed arc along its boundary; the shared square uses that arc as a diagonal and survives. This is a local parity change compatible with arbitrarily long, independently chosen flank words.

### Choosing both words for an exact midpoint

For the triangle seed above the transfer through the center lists the 33 ordered partitions of its sites into three directed paths, allowing empty paths. These are exactly the possibilities between the two ports when its sites lie in the three exterior runs. The left word supplies an 18-entry vector of boundary conditions and the right word a vector of terminal counts. Multiplying them through the central transition in the two possible port orders gives the exact two heights. The [transfer and inverse](triangle_ports.py) implement this without listing the exponentially many Hamiltonian paths.

For example the **reflected word** \(s=10\), with chronological right flank \(10\), selects \(547\to549\). Allowing independent words, \(L=10,\ R=1110\) selects **\(2047\to2049\)**. In both cases the singular change in the odd packings is a pentagon. At midpoint 12 the five-site pair is the first attainable crossing that every transitive exterior misses, by the [complete inverse](CENTRAL.md).

For a finite scan at an integer bound \(B\), delete initial common sources from the left and final common sinks from the right. Write \(m\) for the total remaining flank length. If both words are nonempty, both ports beat the first left site and lose to the last right site. Choose one core site. Every even subset of that site and the \(m-2\) internal flank sites gives an odd cycle through either port and the two ends. The two lists contribute at least \(2^m\) to \(H\) counting each cycle with weight two. If only one word is nonempty, use its extreme site and an appropriate core endpoint for each port: core site 2 beats both ports on the left-flank construction, while the first and second port respectively beat core sites 0 and 1 on the right-flank construction. All \(m-1\) other flank sites are available as the internal subset. Thus \(H\ge1+2^m\) on both sides for \(m\ge2\). The upper bound is \(H\le 66\,3^m\), allowing two port orders, 33 core allocations and three choices per flank site.

**FINITE-EXACT, all flank lengths.** Through midpoint 8,300 these bounds require \(m\le13\). The triangle and two arbitrary words give **262** different unit-crossing midpoints, **213** of which no transitive exterior realizes at any order. The exact brackets about 28, 496 and 8,128 in this family are respectively \((12,30),(468,506),(8122,8140)\). For a crossing at the exponent-61 perfect number the bounds require \(73\le m\le120\). Run the transfer alone for its spectrum, or pass the output file of the transitive solver to reproduce the 213 comparison.

### The 11–13 edge itself reaches all three local clocks with one flank

**PROVED with a finite-exact base table.** Given any even \(D\) and exponents \(a,b,c\ge0\), keep the right flank empty. A left word \(u\,1^k\,v\), with \(|u|+|v|\le11\), gives a midpoint congruent to \(D\bmod 2^a3^b11^c\). All examples still have just one common directed square and gain one pentagon in the packing polynomial.

For fixed \(u,v\) and \(k\ge1\) the midpoint is \(A+B2^k+C3^k\). Only one transitive block varies and each Hamiltonian path can visit it at most three times. Ordered fillings of \(h\) visits count \(h!{k\brace h}\); the three positive widths \(1,2,3\) uniquely determine the coefficients. Use templates with integer coefficients, \(i=v_2(C)\le2,\ j=v_3(B)\le1\), and \(BC\ne0\). On \(k=t+10w\), for a sufficiently large width one may discard nonunit bases modulo the relevant prime power. The surviving values are
\[
 U_2=A+C3^k,\qquad U_3=A+B2^k,\qquad U_{11}=A+B2^k+C3^k .
\]
For any increment \(h>0\) in \(w\) the first two differences have respective valuations \(i+3+v_2(h)\) and \(j+1+v_3(h)\), from \(3^{10}-1\) and \(2^{10}-1\) by factoring or binomial expansion. If
\[
                 93B2^t+5368C3^t\not\equiv0\pmod{11},
\]
the third difference has valuation \(1+v_{11}(h)\), using \(2^{10}=1+11\cdot93,\ 3^{10}=1+11\cdot5368\). Therefore fixing \(t\in\{0,\dots,9\}\) fixes one base class per prime and allows every higher digit of \(w\) to be solved uniquely prime by prime. The finite [atlas and integer lifting algorithm](triangle_lift.py) cover every one of the \(16\cdot9\cdot11=1584\) triples of even residues modulo 32, all residues modulo 9 and modulo 11 by these base classes. Combine the three resulting congruences on \(w\) by CRT, increasing \(k\) by its common period until all discarded nonunit powers vanish.

For the exponent-61 perfect number the atlas selects the single left word \(1^k001100\), with no right word. Its exact midpoint formula is \(7572-29225\,2^k+22092\,3^k\). The width \(k=10596781442126384068660108053345739206\) gives the prescribed residue modulo \(2^{60}3^{20}11^{11}\). Its length exceeds the proven integer size limit of 120 flank sites. This calculation connects the actual 11–13 metagraph nodes to simultaneous modular selection without using two reflected copies of a long run.

## The earlier reflected word has the same odd packing change

For transitive exterior \(0,\ldots,n-1\) set \(c_j=A_j-B_j\). Let \(G(z)\) record the after-minus-before number of individual directed cycles by length, including even cycles. A shell adds one exterior site at either end. A zero shell gives an ordinal source and sink, changing no cycles. A one shell is beaten by both ports on the left and beats both ports on the right. A changed cycle using both shell sites has the same multiplicity in both arc orientations. If it uses exactly one, its nonempty old exterior segment ends at \(j\) or starts there. The one-site cycles on either flank with the arc contribute zero. The total increment is
\[
             G_{\rm new}(z)-G_{\rm old}(z)
                    = z^4\sum_{j=0}^{n-1} c_j
                         \big((1+z)^j+(1+z)^{n-1-j}\big).
\]
This vanishes whenever \(c_j=-c_{n-1-j}\). Any string of reflected shells again has this property. For the core words \(1011,1101\), the changes at exterior separations one and two are respectively \(-1,+1\), all singleton-endpoint contributions summing to zero. Thus \(G(z)=-z^4+z^4(1+z)=z^5\) at every reflected width. No odd-cycle packing with another cycle can change, since the marked arc uses both ports and the leftover exterior is transitive. Its full odd-packing-polynomial difference is \(z_5\). The original six-site seed and the five-site triangle seed therefore implement the same odd packing change through different exteriors.

## Which complements can be blue?

Given a shared directed square \(a\to x\to b\to y\to a\), all four circular rotations are common Hamiltonian paths on those four sites. For each path on the remaining induced tournament, merge its ordered list with any one rotation. At each step take the head that beats the head of the other list, or the only available head. The result is a directed path: after taking a head it beats both possible successors. One can use the four square rotations since \(a,b\) are separated in each list and can never become consecutive. Projection recovers each of the two input lists. Thus at least \(4H(T-\{a,b,x,y\})\) spanning paths survive the flip and present it as a one-tile change on a common board.

A common board with mask \(t\) and flipped nonpath coordinate \(e\) gives a rectangle with corners \(t,t^e,Ct,(Ct)^e\), where \(C\) complements all nonpath coordinates. Its two opposite complement lines place the physical move in the user's metagraph. If both lines were blue, positional reflection would fix \(t,t^e\) and the marked pair. The corresponding anti-involution would exchange \(a,b\), preserving each of the sets of sites on the directed two-step routes \(a\to x\to b\) and \(b\to y\to a\). If both sets have odd size it would need a fixed site in each, impossible since it cannot fix both ends of an arc. In particular a **unique** shared square forces at least one black line in every such rectangle.

For \(n\ge5\) all these unique-square rectangles come in distinct reflected pairs, counting the free coordinate as part of the rectangle. A fixed rectangle would have to fix \(e\). The reflected \(t\) could not be \(t^e\) since the bit at \(e\) is fixed. It could not be \(Ct\) or \(C(t^e)\), since there are at least two reflection-fixed nonpath coordinates and one differs from \(e\). The only remaining case has both sides blue and is excluded above. The two complement lines may individually have very different changes on their other endpoints. Thus the black pairing has a direct interpretation on the physical arc construction, including the explicit \(11\to13\) witness.

At order five there are sixteen marked fixed-path masks of height 11 whose one-coordinate flip gives the height-13 class. All sixteen use a unique shared square. Ten have both complementary lines black, four have only the upper line blue, and two have only the lower line blue. These are counts of marked presentations across all boards of the lower class. The [small replay](packing_square.py) reads the inherited explorer's masks, computes the square and the reflection, and distinguishes a physical one-tile change from the literal black complement line between the two classes.

**Which node could contain the lower reflected witness at exponent 61?** Every original \(s\,1011\,s^*,s\,1101\,s^*\) construction has even total order \(2|s|+6\). A self-converse tournament at even order has \(H\equiv1\bmod4\). Indeed choose a reversing involution; it has no fixed vertex. Its action on directed odd cycles (reverse their cyclic order as well) pairs all of them, since no invariant odd support is possible. In the packing expansion collections of two or more cycles vanish modulo four, leaving \(1+2\cdot(\text{number of odd cycles})\equiv1\). At a midpoint divisible by four, the lower height is \(3\bmod4\). Thus every exact reflected lower witness for the exponent-61 target must lie in a merged **pair** of distinct converse classes; every one of its fixed-path presentations belongs to a black complement line. The upper endpoint may require further information. At midpoint \(2\bmod4\) the role reverses. This degree test concerns the parity of the number of sites and remains valid even if many of the packing cycles intersect. [Inherited length-refined parity theorem](../session130_blue_black_theorems_20261031/inheritance/INHERITANCE_AND_THEORY.md)
