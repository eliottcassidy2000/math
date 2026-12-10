# An additive criterion for one-ray prime cubes: three primes work, four need not

2026-12-10. Continue the [nonradical two-prime square](https://github.com/eliottcassidy2000/math/commit/41bf4838019ae85e9b4e8f7f8f58115ad17613e2), a different setting from [Fermat's monotone radial height criterion](https://github.com/eliottcassidy2000/math/commit/78951d349bc6f0e11980238a42ca9e1d61d6e896). A common positive monomial is read along its ordinary absolute powers, with its residue-dependent transverse weight retained. This yields an exact additive test, implies unrestricted decreasing three-prime face cubes for an appropriate choice of primes, and exhibits a genuine dimension-four obstruction **for that one-ray marking**.

## Criterion for any finite positive mark set

Let \(J\subset\mathbf Z_{>0}\) be finite with all elements below the last-coordinate period \(M\), and prescribe a face complex \(\Delta_j\) for each \(j\in J\). Read the residue \(j\) at \(w\)-weight \(j\), as in the two-prime construction, using positive \(z^jw^j\). Necessary and sufficient for these literal marked face complexes is
\[
 \Delta_j\subseteq\bigcup_{\nu=1}^h \Delta_{j_\nu}
 \quad\text{for every }j=j_1+\cdots+j_h,\qquad j_\nu\in J .
\]
Allow repetitions. Necessity holds for any carry algebra of this form, not only the generated example: at any named transverse face, invert its overlap variables. If \(w^{j_\nu}z^{j_\nu}\) is in the subalgebra on every source of such an ordinary sum, so is their product at the target. This is precisely the complement of the displayed condition; at these marks there is no ambiguity from residue wrap.

For sufficiency let \(E_j\) be the Stanley–Reisner ideal of \(\Delta_j\). As before set \(K_r\) to the sum of the products \(\prod_\nu E_{j_\nu}\) over ordinary sums \(\sum_\nu j_\nu=r\), for all \(1\le r<M\). Use the proper transverse residue ideal \(w^rK_r+(w^{r+1})\), interpreted using the zero divisor of \(w\). For marked \(r\) one has \(K_r=E_r\): the singleton gives one inclusion, and each product is contained in \(E_r\) because a face of \(\Delta_r\) is a face of at least one of its source complexes. Concretely the monomial support of a product generator contains a nonface of each source, so cannot be a face of \(\Delta_r\). The same multiplication, two-frame proper construction and Čech reading prove sufficiency, and every absolute power stays a monoid homomorphism. Whenever both \(j,Nj\) are marked, the named map is the corresponding face restriction (the partition of \(Nj\) into \(N\) copies of \(j\) enforces it).

## Why the full three-cube works

Take three distinct primes \(p_1<p_2<p_3<2p_1\), for example \(7,11,13\), and let the marks be all squarefree subset products, including 1. In any additive decomposition of a marked number \(j\), at least one summand divides \(j\):
- For \(j=1\) or a singleton prime, no smaller nondivisors can sum to \(j\); two such terms would already be at least \(2p_1\), while one earlier distinct prime is not equal to \(j\).
- If \(j\) is a product of two of the primes, every marked nondivisor is divisible by the single omitted prime; their sum cannot be \(j\).
- Every mark divides the product of all three.

A decreasing cube gives \(\Delta_j\subseteq\Delta_{j_\nu}\) whenever \(j_\nu\mid j\), so it satisfies the exact criterion. Hence any decreasing named three-prime face cube is realizable using such a trio, including cubes violating the squarefree union identities. In fact for \(p<q<r\) the exact universality condition in this nonradial marking is \(r\notin p\mathbf Z_{\ge0}+q\mathbf Z_{\ge0}\): the singleton \(r\) is the only target not covered by the divisibility argument. If \(r\) is such a sum, take the decreasing cube that keeps a face only at the source and after applying \(r\), but not after \(p\) or \(q\). If it is not, every additive decomposition has a dividing summand as above. For instance \((5,7,13)\) works here even though \(13>5+7\), distinguishing this test from the monotone radial threshold.

## Four primes force an obstruction for every choice of sizes

For \(a<b<c<d\) distinct primes, the marked target \(cd\) is an ordinary sum \(ua+vb\) with \(u,v>0\). Indeed select \(0\le v<a\) with \(vb\equiv cd\bmod a\); it is nonzero, and \(cd>ab>vb\). Neither \(a\) nor \(b\) divides \(cd\). Prescribe one named face (or an entire common nonvoid complex) at precisely the vertices whose applied-prime set avoids \(a,b\); all other complexes are void. This is a valid decreasing cube. It is present at \(cd\) but absent at both \(a,b\), contradicting the additive criterion. Equivalently the monomial lies in the algebra after the \(a\)- and \(b\)-steps, so the displayed product puts it in after the \(cd\)-step too. Extra transverse variables do not fix this obstruction if all marked monomials remain powers of the same one, since the same product relation holds in every exponent. Different marked vectors or different charts are outside the claim. The same witness embeds in any larger prime cube.

Archive draws: [base-14 Kaprekar arc-walk optima](https://github.com/eliottcassidy2000/math/commit/9992fd71) for keeping exact discrete obstructions separate from a relaxation; [paired Fermat–Collatz routes](https://github.com/eliottcassidy2000/math/commit/24815787) for distinguishing a marked path from another path with the same endpoint; [three exact level-108 readers](https://github.com/eliottcassidy2000/math/commit/8830b57c) for testing when several smaller labels already force the target label.
