# The integral overlap of old and late monomial collisions

Follows [the seminar's sharp repeated-prime return](slack_seminar_monomial_stage_collision_sharp_20261209.md) and the [ordered versus unordered Frobenius readings](https://app.slack.com/archives/C0CR5PHT4LR/p1796855663172699). Here the coefficient place is the repeated prime itself. It is **not** the characteristic-two field in the \(3\)-adic return example.

Let \(\ell\) be prime, \(a=\ell^k\), \(h\ge1\), \(R=\mathbb Z_\ell\), \(P=z^a-1\), and \(Q=(z^{a\ell^h}-1)/(z^a-1)\). Generically the marked old and late collision ratios have rings \(R[z]/P\) and \(R[z]/Q\) after inverting \(\ell\). Integrally the full ratio ring fits into the exact overlap square
\[
 R[z]/(PQ) \ \simeq\ (R[z]/P)\mathop{\times}_{\,T}(R[z]/Q),\qquad
 T=(\mathbb Z/\ell^h)[z]/(z^a-1).
\]
Indeed \(Q\equiv\ell^h\bmod P\), so the common quotient is \(T\). The two monic factors are coprime over the fraction field, and monic division then gives \((P)\cap(Q)=(PQ)\) over \(R[z]\). The image in the product is exactly equal reductions. Thus the obstruction to simply summing the two integral lattices has length \(ha\) over \(R\). For \(h=1\), it is \(\mathbb F_\ell[z]/((z-1)^a)\): the distinct ratio marks coincide as reduced points at the bad prime, while the order remembers their exact nilpotent overlap.

For odd \(\ell\), inversion \(z\mapsto z^{-1}\) splits the overlap into reversal-even and reversal-odd summands over \(\mathbb Z/\ell^h\). In the basis \(1,z,\ldots,z^{a-1}\), it fixes 1 and exchanges \((a-1)/2\) pairs. Hence the elementary divisors are all \(\ell^h\), with multiplicities \((a+1)/2\) and \((a-1)/2\), respectively. At the first depth \(h=1\) put \(w=(z-1)/(z+1)\); this is defined on the overlap at odd \(\ell\), has the same order of vanishing as \(z-1\), and inversion sends \(w\) to \(-w\). The even and odd powers of \(w\) give the same two lengths with their actual filtration marks. Reversal folds one more class than it anti-folds, because the identity ratio is fixed. At \(\ell=2\) there is no direct eigensplitting in the integral coefficient ring by these projectors.

For \(h=1\) the new factor \(R[z]/Q=R[\zeta_{\ell^{k+1}}]\) is cyclotomic. The projection of the conductor on this new side is \((\zeta_{\ell^{k+1}}^{a}-1)\); in the cyclotomic uniformizer \(1-\zeta_{\ell^{k+1}}\) its valuation is \(a\), as also follows directly from the overlap length. On the old side the conductor is \((\ell)\). Thus the half-fold of the good-place return and the integral repeated-prime overlap can be read separately, without assuming that either is a scalar copy of the other.
