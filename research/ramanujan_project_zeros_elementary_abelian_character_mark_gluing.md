# An elementary-abelian character order hides a \(p^r\) digit at a missing mark

The [scalar character completion for \(C_6\)](https://github.com/eliottcassidy2000/math/blob/14c68c1ad334bf58711758770d42a6391ad5f2fb/research/project-zeros-scalar-character-lambda-ring-commuting-frobenius.md) has a different kind of completion when the group is \(G=(C_p)^r\). All nonidentity marks on a line have the same element order \(p\), but they cannot be treated as independent scalar satellites. If all but one line mark are retained, the missing mark is determined modulo \(p^r\), not just modulo \(p\). The full fiber is a coset of \(p^r\mathbb Z\).

## Exact integral image

Write \(a\) for the value at the identity, and \(b_L\) for the value at any nonzero point of a line \(L\subset\mathbb F_p^r\). A rational irreducible apart from the trivial character is indexed by a hyperplane \(H\): inflate the nontrivial rational irreducible of \(C_p\) along \(G/H\). It is the sum of its \(p-1\) distinct nontrivial complex characters, so its value on \(L\) is \(p-1\) if \(L\subset H\) and \(-1\) otherwise. These characters exhaust the rational irreducibles: the nontrivial complex linear characters have Galois orbits of size \(p-1\), and each orbit has exactly one kernel. The indicated sums are realized over \(\mathbb Q\) by the cyclotomic representation of the quotient.

Consequently each \(d_L=(a-b_L)/p\) must be integral. If \(m_H\) denotes the coefficient of the hyperplane irreducible, then \(d=A m\), where \(A_{LH}=1\) if \(L\not\subset H\) and 0 otherwise. Put \(n=(p^r-1)/(p-1)\). Each row and column sum is \(p^{r-1}\); two different lines are simultaneously missed by \(p^{r-2}(p-1)\) hyperplanes. To count them, choose a functional taking nonzero values on the two independent directions and arbitrary values on the remaining basis vectors, then divide by \(p-1\). Hence, for \(r\ge2\),
\[
AA^\top=p^{r-2}(I+(p-1)J),\qquad
m_H=\frac{\sum_L d_L-p\sum_{L\subset H}d_L}{p^{r-1}}.
\]
The second identity follows by inverting the rank-one term and using the column sums. It gives an exact image test: require all displayed \(m_H\) to be integral. The trivial coefficient can then be set to \(a-(p-1)\sum_H m_H\). The index of the full character-value order in \(\mathbb Z^{n+1}\) is
\[
|\det(pA)|=p^{r(n+1)/2}.
\]
The \(r=1\) case is just the one satellite with \(a\equiv b\bmod p\).

## One omitted line and the power operation

With every other mark held fixed, change \(d_L\) on just one line by \(u\). In the formula for \(m_H\), this changes the numerator by \(u\) for \(H\) missing \(L\), and \((1-p)u\) for \(H\) containing \(L\). Both coefficients are units modulo \(p\). Thus, once one completion exists, the allowed changes are exactly the multiples of \(p^{r-1}\) in \(d_L\), i.e. \(p^r\) in \(b_L\). For \(r=2\) the image test simplifies to \(a\equiv b_L\bmod p\) for each line and \(\sum_L d_L\equiv0\bmod p\). In particular \(C_3^2\) fixes its missing line value modulo **9**, not modulo 3. The missing congruence is a whole-projective-line condition.

All rational characters are constant along a nonzero line. The Adams rule \(\psi^\ell(\chi)(g)=\chi(g^\ell)\) therefore fixes every mark for \(\ell\ne p\), and collapses every line value to \(a\) for \(\ell=p\). Suppressing any set of line marks preserves the Adams and exterior-power operations: each power of each retained element stays in that line or reaches the identity. Thus the Frobenius-lift data can survive unchanged while the full character order contains a stricter integral incidence condition. This is a scalar representation-ring result, not a verification of the Lean projective adapter or an identification of an absolute shtuka.

The useful parallel is with the [unit-wheel Smith count](https://github.com/eliottcassidy2000/math/blob/153495cc4df16a3dec0e3e72c09f5b8144bb7297/research/ramanujan_gilbreath_tied_wheel_characteristic_polynomial.md): testing every first digit can miss an integral incidence relation. In the character order the missing datum is explicit and changes with rank even though all nontrivial element orders stay \(p\).

## Same rational Frobenius maps, larger integral order

The character order need not be maximal for those maps. The largest suborder of \(\mathbb Z^{n+1}\) on which these rational Adams maps are Frobenius lifts is the star order \(b_L\equiv a\bmod p\), with no incidence equation. Necessity follows coordinatewise from \(\psi^p(x)-x^p\in p\mathbb Z^{n+1}\). For sufficiency, the coordinate difference of \((\psi^p(x)-x^p)/p\) between the center and line \(L\) is \((a^p-b_L^p)/p\), divisible by \(p\) because \(a\equiv b_L\bmod p\) and the binomial theorem gives \(a^p\equiv b_L^p\bmod p^2\). At any other prime \(\ell\), the Adams map is the identity; dividing \(x-x^\ell\) by \(\ell\) preserves the mod-\(p\) congruences since \(\ell\) is a unit modulo \(p\). Therefore every prime-specific Frobenius congruence holds in this bigger star order itself. The character order's extra index in it is \(p^{r(n+1)/2-n}\). For \(r=2\) this is \(p\), exactly the single incidence equation on the divided line differences. Compare the [maximal face order](https://github.com/eliottcassidy2000/math/blob/039e932e71d16ef65b202cb4cdec2978e1b976c1/research/scalar-face-order-maximal-integral-deletion-frobenius.md): fixed rational lifts do not alone determine which smaller integral order was intended.
