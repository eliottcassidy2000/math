# The aliquot deficit of Beal/CM monodromy at every odd level

The [36-to-1728 dictionary](https://github.com/eliottcassidy2000/math/blob/882d1e82719951cf66a8d3a6121834f3c7289912/research/beal-aliquot-support-cm-monodromy-and-frequency-overlap.md) identifies an abstract group, not an isogeny of the [Beal normal carrier](https://github.com/eliottcassidy2000/math/blob/e110d8767538d70dbd0ec7db3e36ff972f596a4d/research/beal-genus-four-jacobian-two-elliptic-twists.md). The exact proper-subgroup-order deficit extends from 36 to **every odd level**, and is governed by the same \(\chi(-1)\) register that distinguishes split from nonsplit nodes.

Fix odd n≥3 and set
\[
 V=(\mathbb Z/n)^2,\qquad G_n=V\rtimes C_4,\qquad
 J(x,y)=(-y,x).
\]
This is the affine quarter-turn group on the n-torsion of the square CM complex torus with \(j=1728\). It is also the geometric normal-closure group of the same Beal quarter-turn model with \(U^n=-i(a+i)/(a-i)\) and \(X=a^4\). The two rotated Kummer classes have disjoint primitive zero–pole pairs, so their exponent directions give \(C_n^2\); the quarter turn exchanges them and inverts at the wrap, using the odd n-th root −1 of −1. In particular the order is \(4n^2\), and its normal curve has genus \((n-1)^2\), by its four branch points of order n. At n=3 these are 36 and 4.

## Distinct proper subgroup orders

Write \(n=\prod p^{e_p}\). Among divisors of \(4n^2\), a divisor of the form d or 2d with \(d\mid n^2\) is always realized. A divisor 4d is realized **iff**
\[
 v_p(d)\text{ is even for every }p\equiv3\pmod4\text{ dividing }n.
\]
This includes the full group 4n², to be removed from a proper-subgroup sum.

Indeed, a subgroup with projection of order k in \(C_4\) has kernel W in V invariant under that projection. It exists for every invariant W by taking the semidirect product. For k=1 or 2 every additive subgroup is invariant (the nonidentity action at k=2 is −1), and every divisor of \(n^2\) occurs as its size. For k=4, identify V with \(\mathbb Z[i]/n\); an additive subgroup stable under i is an ideal. At an inert prime p≡3 mod 4 the local ideals are a single chain with sizes \(1,p^2,\ldots,p^{2e_p}\). At a split prime p≡1 mod 4 independent ideals in the two factors have every size \(p^j\) with \(0\le j\le2e_p\). This is exactly the same square-class gate as testing whether the quarter turn has a rational invariant line mod p.

Thus, defining
\[
 S_{\rm adm}(n)=\prod_{p\equiv1(4)}(1+p+\cdots+p^{2e_p})
                 \prod_{p\equiv3(4)}(1+p^2+\cdots+p^{2e_p}),
\]
the sum of **distinct** proper subgroup orders is
\[
 3\sigma(n^2)+4S_{\rm adm}(n)-4n^2.
\]
The ordinary aliquot sum of \(4n^2\) is \(7\sigma(n^2)-4n^2\), so the exact deficit is \(4(\sigma(n^2)-S_{\rm adm}(n))\). It vanishes precisely when n has no inert prime factor. At n=3, \(S_{\rm adm}=10,\ \sigma(9)=13\), giving deficit 12 and distinct-order sum 43 rather than 55.

## Multiplicity gives a different aliquot ledger

For k=2 or 4 and an invariant kernel W, the number of subgroups with that kernel and projection is **\(|V/W|\)**. In the quotient by W such a subgroup is the graph of a complement. Fix the chosen generator c of the projected cyclic group. It can be lifted to exactly \((x,c)\) for any x∈V/W: the geometric sum \(1+c+\cdots+c^{k-1}\) is zero on the quotient (literally \(1-1\) or \(1+J-1-J\)). Different x yield different complements, since a complement has exactly one element over c. Each subgroup of this kernel/projection stratum has size \(k|W|\), so the **weighted contribution of one kernel** is the constant \(kn^2\), regardless of its depth.

If \(A(n)\) is the number of additive subgroups of V, \(W(n)\) the sum of their orders, and \(I(n)\) the number of invariant ideals, then the multiplicity-weighted proper sum is
\[
 W(n)+2n^2 A(n)+4n^2(I(n)-1).
\]
Here \(I(n)=\prod_{p\equiv1(4)}(e_p+1)^2\prod_{p\equiv3(4)}(e_p+1)\). At an odd prime level \(\ell\) this specializes to
\[
 2\ell^3+(12+4b)\ell^2+\ell+1,\qquad
 b=\begin{cases}2&\ell\equiv1\pmod4,\\0&\ell\equiv3\pmod4.\end{cases}
\]
At 3 this is 166. This is why 43,55,166 are not competing answers to a single question: the first counts distinct realized orders, the second all abstract divisors, and the third counts all actual subgroups with multiplicity. The same orientation bit that is visible at the nodes is what opens or closes entire 4d strata in the group. Neither ledger is the spectral-frequency overlap \(13/20\), which changes with the chosen integration window.
