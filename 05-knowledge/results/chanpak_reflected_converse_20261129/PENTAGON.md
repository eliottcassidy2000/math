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
