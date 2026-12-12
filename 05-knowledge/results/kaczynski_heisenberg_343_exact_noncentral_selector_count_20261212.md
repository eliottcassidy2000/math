# The 343-site Heisenberg group has one genuinely matrix-valued selector pair

[Euler's nonabelian selector theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797034476690339) pairs the finite-field Wedderburn factors by inversion. The upper-unitriangular Heisenberg group over \(\mathbb F_q\), \(q=\ell^k\) odd and \(\operatorname{ord}_\ell(2)=f\) odd, gives a closed formula. At \(q=7\) there are eight scalar pairs and exactly one matrix pair \(\operatorname{Mat}_7(\mathbb F_8)\) in either half. Thus the 343-site example really has nonlinear, noncentral selector choices, not just conjugacy-orbit switches.

Write elements as \((x,y,z)\in\mathbb F_q^3\), with central law \(z+z'+xy'\). Over an algebraic closure of characteristic 2, there are \(q^2\) linear characters, from the \(x,y\) quotient. For each nontrivial additive central character \(\psi\), define a representation on functions \(\mathbb F_q\to\bar{\mathbb F}_2\) by
\[
 ((x,y,z)f)(t)=\psi(z+yt)f(t+x).
\]
Composition gives the displayed group law. The commuting multipliers indexed by \(y\) have distinct simultaneous characters at distinct \(t\); the shifts act transitively on those one-dimensional spaces. Hence the representation is irreducible of dimension \(q\). Distinct nontrivial central characters give inequivalent representations. These exhaust the algebra since \(q^2+(q-1)q^2=q^3\).

Coefficient Frobenius doubles each additive character. Every nontrivial orbit has length \(f\), since the additive characters have exponent \(\ell\). The representations above are already given by matrices over \(\mathbb F_{2^f}\), so the exact binary-algebra factors are
\[
 \mathbb F_2\ \times\
 \big(\mathbb F_{2^f}\big)^{(q^2-1)/f}\ \times\
 \big(\operatorname{Mat}_q(\mathbb F_{2^f})\big)^{(q-1)/f}.
\]
Inversion pairs each nontrivial orbit with its inverse (they are distinct because \(f\) is odd). The trivial augmentation is fixed by excluding the identity from the selector. Each scalar pair gives two options. On each matrix pair, one arbitrary idempotent in a factor determines the other by the complement of its inversion image. A rank \(r\) idempotent corresponds to its image and a complementary kernel, giving \({q\brack r}_{2^f}(2^f)^{r(q-r)}\). Accordingly the exact number of selectors on this labeled group is
\[
 2^{(q^2-1)/(2f)}
 \left[\sum_{r=0}^{q}
 {q\brack r}_{2^f}(2^f)^{r(q-r)}
 \right]^{(q-1)/(2f)}.
\]
For \(q=7\), \(f=3\), the count is \(2^8\sum_{r=0}^7{7\brack r}_8\,8^{r(7-r)}\), of which exactly \(2^9\) are central (only ranks 0 and 7 on the matrix factor). This counts marked connection sets, not orbits under group automorphisms and not tournament isomorphism classes.
