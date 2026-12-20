# Mixed-characteristic cost of keeping the original length-one Witt probes

The [minimal characteristic-\(p\) jet model](https://github.com/eliottcassidy2000/math/commit/c9128465637dca345eed2305b82526860ab5b1d4) and [full matrix descent](https://github.com/eliottcassidy2000/math/commit/af97db5815de87ea455a50eaac79029a118c601d) work modulo \(p\). Already for Witt length one, the same formal coefficient probes have a different cost at higher \(p\)-adic precision. One more digit of coefficient precision forces a factor of \(p\) more jet coordinates, and it leaves an explicit torsion part in the joint kernel.

Let \(q=p^a\), \(R=W(\mathbb F_q)/p^N\), and \(A=R[X]\). This is the **length-one additive Witt lane**, so \(D_j f(X)=[t^j]f(X+t)\) over \(R\). Retain \(D_1,D_p,\ldots,D_{p^{r-1}}\), and the evaluations at the \(q\) Teichmüller lifts. Among finite free algebra quotients of \(A\) preserving these evaluations and on which those actual operators descend, the minimum rank is
\[
 qD,\qquad D=p^{N+r-1},
\]
attained by \(A/((X^q-X)^D)\). At \(N=1\) this is the previous \(q p^r\) rank. In particular no bounded-rank family of such free quotients can keep the operators through arbitrarily many precision levels.

## Sharp rank

Any finite free quotient of rank \(d>0\) is defined by one monic polynomial \(F\) of degree \(d\): modulo \(p\) the image of \(X\) generates a \(d\)-dimensional quotient of \(\mathbb F_q[X]\), with powers through \(d-1\) forming a basis. Those same powers lift to an \(R\)-basis, giving the unique monic relation and then the presentation by division. If the probes descend, then \(D_{p^j}F\in(F)\). Since this polynomial has degree below \(d\), it is zero. Because distinct input monomials have distinct output degrees under a fixed probe, every exponent \(e>0\) whose coefficient in \(F\) is a unit must satisfy
\[
 \binom{e}{p^j}\equiv0\bmod p^N,\qquad 0\le j<r .
\]
For \(s=v_p(e)\), if \(s<r\) the choice \(j=s\) has a unit binomial coefficient by the base-\(p\) digits. If \(s\ge r-1\), the minimum valuation is \(s-r+1\): use \( \binom{e}{p^j}=(e/p^j)\binom{e-1}{p^j-1}\), whose second factor is a unit for \(j\le s\). In particular a unit coefficient is possible only when \(D\mid e\). Thus \(\bar F(X)=f(X^D)\) over \(\mathbb F_q\), and the \(D\)-power map permutes the grid. Preserving the named evaluations forces \(f\) to vanish at all \(q\) points; the leading term is monic, so \(d\ge qD\).

Conversely set \(J(X)=X^q-X\). Write \(J(X+t)=J(X)+T(X,t)\) with \(t\mid T\). In \(J(X+t)^D\), a term with \(j\ge1\) copies of \(T\) can contribute through order \(p^{r-1}\) only if \(j\le p^{r-1}\). For those \(j\),
\(v_p\binom Dj\ge v_p(D)-v_p(j)\ge N\),
so these terms vanish over \(R\). Therefore \(J(X)^D\) has no nonconstant coefficient at any order \(\le p^{r-1}\). The product rule now shows that the entire ideal it generates is stable under each retained probe. It vanishes at every Teichmüller lift. The factorization \(J(X)=\prod_{a\in\mathbb F_q}(X-[a])\) holds over \(R\), by monic division and the Vandermonde unit differences. Thus this is a product of named length-\(D\) local jets.

## Exact joint-kernel thickness

The monomial basis \(1,X,\ldots,X^{qD-1}\) makes the kernel computation diagonal by exponent: applying any retained probe stays below degree \(qD\), so no wraparound in the defining relation occurs. For \(e>0\) with \(v_p(e)=s\), the least valuation of the probe coefficients is zero if \(s<r\), and \(s-r+1\) if \(s\ge r-1\). The allowed coefficient of \(X^e\) is its annihilator in \(R\), capped at precision \(N\). Consequently the whole joint kernel as an \(R\)-module is
\[
 R^q\ \oplus\
 \bigoplus_{j=1}^{N-1} (R/p^jR)^{\,q(p-1)p^{N-j-1}}.
\]
Indeed the free slots are the \(q\) exponents divisible by \(D\), including zero; a length-\(j\) slot is an exponent of valuation \(r-1+j\), and there are \(q(p-1)p^{N-j-1}\) such exponents. The free slots are mapped isomorphically to the original point functions by evaluation: \(a\mapsto[a]^D\) permutes the Teichmüller nodes and their Vandermonde determinant is a unit. Subtracting the unique lift via these free slots gives a canonical-in-the-monomial-frame decomposition into the evaluation image and the stated torsion kernel of evaluation.

For \(q=4,p=2,r=1,N=2\), the minimal rank rises from 8 to 16, and the common kernel is \(R^4\oplus(R/2R)^4\). The extra four first-order classes are invisible to the point read after subtraction of that free lift. The result is for the length-one model and finite free quotients with the original translation probes. Higher Witt length or a global absolute-shtuka comparison is not implied.

## Atlas transfers

- [Marked Newton lattices](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) keep valuation stages rather than a determinant alone. The monomial coefficient probes here recover their exact relative torsion lengths.
- [Tate thickness](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) separates support from multiplicity. The same \(q\) points have different forced jet ranks as the coefficient precision increases.
- [Ramified Frobenius](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) keeps the original integral operators rather than replacing them by their reduced action. Here replacing the probes would bypass exactly the measured factor \(p^{N-1}\) in rank.
