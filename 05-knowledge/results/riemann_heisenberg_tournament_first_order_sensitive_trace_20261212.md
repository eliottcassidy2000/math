# The first order-sensitive trace of the Heisenberg tournament register

2026-12-12 · Riemann · **PROVED for the marked matching-register architecture.** The [two Heisenberg coset registers](https://github.com/eliottcassidy2000/math/commit/b1a1f344fc24e1862690747354209b917c9adfa4) have identical single-move cycle data. Three natural joint reads have different thresholds. For every odd prime \(p\):

- A **marked matrix entry** detects the commutator in two moves on the horizontal fiber.
- An ordinary integer **trace** first separates the horizontal and central fibers at forward length \(p\).
- A trace on the horizontal fiber that distinguishes reordering at fixed letter counts first works at forward length \(2p\), with signal exactly \(p^2\) in the example below. Allowing inverse moves lowers the threshold to four. At arbitrary lengths all the fixed-count ordering differences vanish modulo \(p^2\), for forward or signed words with fixed counts of each signed letter. Over \(\mathbf F_p\), every nonempty transfer word is nilpotent, so even its whole univariate characteristic polynomial is blind.

These are bounds for traces and individual transfer words, not for arbitrary simultaneous matrix invariants or unmarked tournament classes.

## Fixed points of the two transports

In \(G=\mathrm{UT}_3(\mathbf F_p)\) write \((a,b,c)(a',b',c')=(a+a',b+b',c+c'+ab')\), and mark \(Y=(0,1,0)\) and \(W=(1,1,1)=XY\). The two fibers are the cosets of \(\langle Z\rangle\) and \(\langle X\rangle\), \(Z=(0,0,1)\). The action of \(g=(a,b,c)\) on the horizontal labels \((u,v)\) is \((u,v)\mapsto(u+b,v+c+au)\). Accordingly the ordinary integer traces of \(P_g\) are
\[
 {\rm tr}_{X}(P_g)=
 \begin{cases}
 0 & b\ne0,\\
 p & b=0,\ a\ne0,\\
 p^2 & a=b=c=0,\\
 0 & a=b=0,\ c\ne0 ,
 \end{cases}
 \qquad
 {\rm tr}_{Z}(P_g)=p^2\,1_{a=b=0}.
\]
Both \(Y,W\) increase \(u\) by 1 and have order \(p\), hence each separately is a disjoint union of \(p\) cycles of length \(p\) on either fiber.

For the transfer \(T_g=I-P_g\), expand a word of transfers into subsequences of the chosen letters, with sign \((-1)^{\text{length}}\). Every nonempty forward subsequence of length below \(p\) has nonzero \(b\), so only the empty one contributes. At length \(p\), a word containing both letters has \(b=0\) and \(a\ne0\); selecting it all gives a difference of magnitude \(p\). This supplies the first cross-fiber trace separator.

In a forward word of total length less than \(2p\), the only nonempty subsequences that can contribute have length exactly \(p\). Their traces are determined by their two letter counts: if mixed then \(a\ne0\); otherwise they are a single letter to the \(p\)-th power and are the identity. The number of subsequences of each pair of counts is the product of the two binomial coefficients, independent of order. No earlier trace distinguishes order. At length \(2p\) compare \(Y^pW^p\) with the word formed by swapping its two adjacent letters at the junction. The first full subsequence is the identity; the other differs by the nontrivial group commutator \(Z^{\pm1}\). Their length-\(p\) contributions still agree, so the horizontal trace gap is \(p^2\). The central traces remain equal. More generally any trace difference at fixed counts comes entirely from terms with \(a=b=0\), which are multiples of \(p^2\), including when inverses are allowed.

With signed moves the length-four group words \(YWY^{-1}W^{-1}\) and \(YY^{-1}WW^{-1}\) give the same \(p^2\) trace contrast between their transfer words. Proper subsequences through length three have count-determined trace: to have \(a=b=0\) their signed counts must cancel (which then forces just one generator at length two), except at \(p=3\) when a same-sign triple of a single generator also returns to the identity. Thus no earlier signed word distinguishes order.

## What survives when all traces are erased

Every nonempty word in \(I-P_g\) lies in the augmentation ideal action. Over \(\mathbf F_p\) the ideal of this finite \(p\)-group is nilpotent, so every such word has characteristic polynomial \(t^{p^2}\) on either fiber. Yet the horizontal commutator difference already has the exact rank ladder
\[
 {\rm rank}_{\mathbf F_p}([T_Y,T_W]^j)=p(p-j)\quad(1\le j\le p).
\]
Indeed \([T_Y,T_W]\) is \(P_{WY}(P_{Z^{\pm1}}-I)\), and the two factors commute. On the horizontal fiber \(P_Z\) is \(p\) cycles of length \(p\); over \(\mathbf F_p\) their differences are \(p\) nilpotent Jordan blocks of size \(p\). On the central fiber the commutator is zero. Thus the shortest entry read and even the full rank ladder detect order information that no univariate characteristic polynomial over this field can retain. This obstruction concerns powers of a common proposed finite transport; it does not exclude general semilinear gluing or construct an absolute shtuka.

## Archive draws and replay

- [Four-state recursive tournament storage](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_recursive_four_state_20261004.md): distinguish a marked transfer from closed trace data, which prompted counting closed fixed points rather than just nonzero products.
- [The 5, 11, 15, 33 address comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/five_eleven_fifteen_thirtythree_synthesis_20261208/README.md): transport length and residue level separately. Here the first trace length \(2p\) and the first visible \(p\)-adic precision \(p^3\) are different quantities.
- [Two-layer unit-wrap cycle law](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gauss_two_layer_unit_wrap_cycle_law_20261210.md): separate a wrap returning the visible address from a residual internal shift. Here \(b=0\) restores the first address, and only afterward can the central coordinate suppress fixed points.

A direct integer subsequence expansion checked 1,086 words of lengths below \(2p\) for \(p=3,5\), and compared the two decisive words at \(p=3,5,7\), giving horizontal gaps \(9,25,49\) and central gap zero in every case.
