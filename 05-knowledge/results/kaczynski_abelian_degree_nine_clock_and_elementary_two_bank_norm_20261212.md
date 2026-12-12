# The degree-nine minimum for all even abelian clocks, and a four-bank norm law

2026-12-12. [The degree-nine cyclic minimum is 80](https://github.com/eliottcassidy2000/math/commit/a60cc63d3aa162946552b2eeb1876fbd1ececbed). The same minimum holds for **every finite abelian even address group**, not only cyclic groups. The new issue at order 76 is its noncyclic group. Related relative difference-set language is in [Gordon's paper](https://arxiv.org/abs/2501.14924).

## The noncyclic 76-clock is impossible

In an abelian group, a nonzero involution is unusable as an ordered difference of Sidon marks, since reversing the pair gives the same difference. The only noncyclic abelian group of order 76 is \(\mathbb Z/19\times(\mathbb Z/2)^2\). Nine marks supply 72 distinct nonzero ordered differences, and there are exactly three nonzero involutions, exhausting all missing nonzero residues. Thus the forbidden set is precisely the 2-primary subgroup \(H=(\mathbb Z/2)^2\), together with the automatically forbidden zero.

Apply any nontrivial real character of \(H\) to the signed group-ring mark sum, obtaining \(A(x)\in\mathbb Z[x]/(x^{19}-1)\). Projection onto \(\mathbb Z/19\) is injective, since two marks on one quotient fiber would give a forbidden difference, so \(A\) has nine coefficients \(\pm1\). The character sum on \(H\) is zero, which kills all the covered-difference terms and leaves
\[
 A(x)A(x^{-1})=9 \pmod{x^{19}-1}.
\]
But \(3^9=-1\bmod19\). Over characteristic three every nineteenth root has inverse equal to its \(3^9\)-th power. Hence the reduced polynomial \(A\) vanishes at every nineteenth root, impossible for a nonzero polynomial of degree below 19. The groups of orders 74 and 78 are cyclic, already excluded; the Sidon counting lower bound is 73, and the 80 witness is cyclic. This proves the minimum among all even abelian clocks, with no classification of the quotient biplane required.

## The exact distribution across a split elementary 2-bank

More generally suppose \(G=K\times H\) with \(K\) of odd order, \(H=(\mathbb Z/2)^b\) of size \(L\ge2\), and a Sidon set of odd size \(d>1\) in an address group of exact order \(d(d-1)+L\). The involutions again exhaust the missing nonzero differences, so \(H\) is precisely the forbidden subgroup. Write \(n_h\) for the number of marks above the \(h\)-th 2-bank. Specializing the group-ring identity at the trivial character on \(K\), every nontrivial \(\chi\) on \(H\) has
\[
 \left(\sum_h n_h\chi(h)\right)^2=d.
\]
Therefore \(d=t^2\) with odd \(t\). Write the nontrivial Fourier values as \(t\epsilon_\chi\), \(\epsilon_\chi=\pm1\), and put \(W_h=\sum_{\chi\ne1}\epsilon_\chi\chi(h)\). Inversion gives \(Ln_h=t^2+tW_h\), so \(W_h\equiv-t\bmod L\). The \(W_h\) are odd, lie in \([-L+1,L-1]\), and have mean zero and mean square \(L-1\) by orthogonality. Since they share a residue, they take only two values \(-k,L-k\), with \(1\le k\le L-1\). The mean forces exactly \(k\) copies of the higher value; the second moment gives \(k(L-k)=L-1\), so \(k=1\) or \(L-1\).

Thus \(t\equiv\pm1\bmod L\) and **all but one bank have exactly the same occupancy**. For \(t\equiv1\), one bank has \((t^2+t(L-1))/L\) marks and the others have \((t^2-t)/L\); in the other sign case one bank has \((t^2-t(L-1))/L\) and the others have \((t^2+t)/L\). When \(L=2\) both alternatives are equivalent up to which bank is called exceptional. For the excluded degree-nine noncyclic 76-clock this would be \((0,3,3,3)\). The conclusion describes the forced parity geometry of any putative saturated lift, and is separate from realizability.
