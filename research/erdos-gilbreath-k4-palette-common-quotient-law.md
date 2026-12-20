# The tetrahedral mask law depends on the parity of the common quotient

[The regular tetrahedral example](https://github.com/eliottcassidy2000/math/blob/6850ed0e9fb65f66b69a90faf458f7b1aa704159/research/erdos-gilbreath-three-mask-k4-torsion.md) detects involutions even though all three pairs are independent. Here are the full joint law and the exact criterion for arbitrary nonempty palettes. For three actions of \(\Gamma\) with kernels \(K_1,K_2,K_3\), put \(Q=\Gamma/(K_1K_2K_3)\). Then:

**The three tetrahedral mask counts are jointly independent if and only if \(|Q|\) is odd.** The analogous [parallel-path ring](https://github.com/eliottcassidy2000/math/blob/897c09b80779256c52a5957a9b3a98c999eccfbd/research/cauchy-gilbreath-holonomy-pure-cycle-dependence.md) requires the common quotient to be trivial. A nontrivial odd common quotient therefore distinguishes the two support graphs.

## The full law before reading the palettes

Gauge a star to the identity and let \(a,b,c\) be the remaining independent uniform chord labels. With the same right-action orientations, the three oriented holonomies are \(A=ab,\ B=cb^{-1},\ C=a^{-1}c\). For prescribed \(A,B,C\), both \(b=a^{-1}A\) and \(c=Bb\) are determined once \(a\) is chosen. The remaining condition is \(C=a^{-1}Ba^{-1}A\), equivalently
\[
 (a^{-1}B)^2=CA^{-1}B .
\]
Thus the likelihood of a triple relative to three independent uniforms is the number of square roots of \(CA^{-1}B\) in \(\Gamma\). This is an exact law, not merely a third moment.

Now retain only the three action images, i.e. reduce each of \(A,B,C\) by its own kernel. Under the independent comparison law, conditional on these cosets, \(CA^{-1}B\) is uniform in the prescribed coset of \(K_1K_2K_3\): the individual kernels are normal, can be moved to the right, and the product of independent uniforms on normal subgroups is uniform on their product. The average root count on a coset \(tK\) of \(K=K_1K_2K_3\) is the root count of \(\bar t\) in \(Q\), since every root in \(Q\) has exactly \(|K|\) representatives. Consequently the exact likelihood of the triple of action images is the square-root count of \(\bar C\bar A^{-1}\bar B\) in the common quotient.

If \(|Q|\) is odd every element has exactly one square root: a square root generates the same cyclic subgroup as its square, and squaring is bijective on that odd cyclic subgroup. The actions are consequently independent, so their fixed-color counts are independent. If \(|Q|\) is even, take the event that each palette count attains its maximum (every color fixed). This is exactly membership in the corresponding kernel, even for a nontransitive palette. Relative to the product of its marginal probabilities, the all-three event is enhanced by \(\#\{q\in Q:q^2=1\}>1\). The counts are not independent. Each pair remains independent as before.

For example let \(\Gamma=S_3\) with two natural three-color palettes and one sign palette. The common quotient is \(C_2\), so the simultaneous maximum is twice as likely as independence predicts. Give all three slots instead the faithful natural palette of \(C_3\): the common quotient is nontrivial, but the tetrahedral counts are independent despite that shared action. This concerns finite wheel labels, not prime adjacency.
