# Mac Lane's pentagon on marked tournament transfers

This connects the [Petersen pentagon/frieze labels](https://github.com/eliottcassidy2000/math/commit/31b2eb1caf1e510da80d2477b06b557cd2888118), [Collatz carry and coherence work](https://github.com/eliottcassidy2000/math/commit/ac86bdecd35c94c22f638b88865f66b401d3c8c9), and the [finite six-operation model](../six_site_functors_f1_shtuka_20261208/README.md). The three pentagons must be kept distinct: a geometric five-cycle, the reassociation of four inputs, and a possible holonomy calculation on the graph of comparisons.

## Literal coherence on the marked spans

Let \(X\) be the tournament groupoid including converse, \(F\) the framed groupoid, and \(L=(X\xleftarrow{f}F\xrightarrow{fc}X)\) the recorded flip span. For four successive moves every iterated homotopy pullback description is equivalent to the groupoid of flat records
\[
 (h_1,h_2,h_3,h_4;\ u_1,u_2,u_3),\qquad
 u_i:fc(h_i)\overset{\sim}{\longrightarrow}f(h_{i+1}).
\]
Morphism data are the four maps on the frames making the three named isomorphism squares commute. The associator only changes parentheses, not any of the seven records. Both routes around [Mac Lane's pentagon](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf) give the same flat record and the same morphism. Left Kan base change on the same overlaps gives coherent comparisons for the \(f_!g^*\)-type composite kernels in the six-operation test. The old Collatz carry formula is a parallel exact principle: carry is composed with both endpoint scalings, not replaced by an anonymous residue.

There are five ordered bracketings of the four moves. Mirror reversal of the order and the trees fixes \((ab)(cd)\), and swaps \(((ab)c)d\) with \(a(b(cd))\), and \((a(bc))d\) with \(a((bc)d)\). This gives the literal \(1+2+2\) behind the earlier pentagon-fan reflection. These bracketings are not the four tournament isomorphism classes at order four. Ordered join of four singleton tournaments represents the same transitive class in all five bracketings.

Using the discrete frame atlas \(P\to X\), four specified frames at the same coarse node have \(|G|^3\) comparison records there, with \(G\) the merged stabilizer. For the transitive four-vertex class this is 8; at six vertices, \(C_3\Rightarrow C_3\) has merged stabilizer order 18 and gives 5832. A coarse quotient gives one record in either case. Matrix multiplication or coarse relation composition can still be associative; it is the lift and its phase, not formal associativity of scalar counts, that is lost.

## A coherent sign the unsigned pentagon cannot see

At a self-converse node the merged stabilizer \(G\) has its parity homomorphism to \(C_2\). It splits: the ordinary automorphism group has odd order, so a Sylow 2-subgroup has order two and maps isomorphically to \(C_2\). At a chiral node the parity-changing stabilizer is absent.

Ask which scalar, normalized associators can be placed on words in the parity labels \(a,b,c\in\{0,1\}\), with any argument zero making the scalar 1. For units in a field or commutative ring, the only free entry is \(\alpha(1,1,1)=u\). The pentagon at \(a=b=c=d=1\) says \(u^2=1\), and every other evaluation is then automatic. Equivalently
\[
 \alpha(a,b,c)=u^{abc}.
\]
No normalized change of the binary product comparisons removes \(u\): its 2-cochain coboundary at \((1,1,1)\) is 1, by cancellation of the two binary values and normalization. Thus the versions \(u=+1\) and \(u=-1\) over \(\mathbb Q\) are genuinely inequivalent as parity-graded comparison data, although the same pentagon closes and all unsigned counts agree. Pulling this sign back along \(G\to C_2\) stays nontrivial, since restricting to the splitting involution recovers it.

This is a pointed associator model on parity words, not a claim that either sign can be imposed on Scholze's six operations without further naturality. It cleanly separates two tests. Over \(\mathbb Q\), averaging removes the additive Tate obstruction from the six-site coarse projection, but does not remove this coherent multiplicative sign. Over \(\mathbb F_2\), the two signs coincide, while the blue Tate groups remain. “Invert 2” and “forget the sign” are not the same operation.

The concrete requirement for the absolute-shtuka analogy is now sharper: retaining associativity on coarse outputs is not enough. One must supply comparison isomorphisms on overlaps, and coherent higher comparisons, in the coefficient category being used.
