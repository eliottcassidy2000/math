# A single split prime separates all edge-root signs

This extends the [square and cube edge readings](slack_seminar_rectangle_edge_polynomials_frobenius_splitting_20261210.md) to the entire odd-index family under one primality hypothesis. Write
\[
Q_s(m)=\sum_{\ell=0}^{s-1}2^\ell\binom{m+\ell}{\ell}.
\]
It obeys \(Q_s(-s-1-m)=(-1)^{s-1}Q_s(m)\): both sides agree at \(m=-1,\ldots,-s\), since \(Q_s(-j)=(-1)^{j-1}\) there by the binomial theorem. Thus for \(s=2n+1\),
\[
Q_{2n+1}(m)=f_n\big((m+n+1)^2\big),\qquad f_n(0)=(-1)^n.
\]

**The split-place theorem.** Suppose \(p=2n-1\) is prime and \(f_n\) is irreducible over \(\mathbf Q\). If its permutation Galois group is \(U\le S_n\), the Galois group of the centered edge polynomial is \(C_2^n\rtimes U\), acting on its \(n\) signed pairs. No extra independence hypothesis is needed.

Indeed, multiply \(Q_{2n+1}\) by \(p\). Its coefficients are \(p\)-integral and only the two summands \(\ell=p,p+1\) can survive modulo \(p\). Wilson's theorem and the product of a full residue system give
\[
pQ_{2n+1}(m)\equiv -\big(2+4(m+1)\big)(m^p-m)
=-4(u^{p+1}-u^2),\qquad u=m+n+1.
\]
Consequently \(pf_n(T)\equiv-4T(T^{n-1}-1)\), which splits simply over \(\mathbf F_p\) into zero and all nonzero squares. All roots lie in \(\mathbf Q_p\), and exactly one has valuation 1 by the constant term \(p(-1)^n\). In the splitting field, transitivity puts any chosen root alone at odd valuation at a suitable place. The \(n\) square classes are therefore independent: test any nonempty product at a place assigned to just one of its factors. Adjoining all square roots increases degree by \(2^n\). The resulting permutation group embeds in the stated signed group and has its full order.

**Ninth rung.** Here \(n=4\) and
\[
315 f_4(T)=2T^4-56T^3+448T^2-1024T+315.
\]
It is irreducible modulo 13 and has factor degrees \(1+3\) modulo 11. For a short replay of the irreducibility check, reduce the polynomial mod 13, test its 13 values, then test every candidate monic quadratic \(T^2+iT+j\), \(0\le i,j<13\), by division; none divides. Mod 11 the only root is 7 and no monic quadratic divides, giving \(1+3\). The group contains a 4-cycle and a 3-cycle and is transitive, hence is \(S_4\). The special sign-separating prime is 7. Therefore rung nine has the full \(B_4=C_2^4\rtimes S_4\), order 384, on the eight signed coordinate directions, equivalently the vertices of a four-dimensional cross polytope or the facets of a four-cube.

**Conditional sign bias in every full signed group.** For \(B_n\), let \(E\) mean at least one signed direction is fixed, and let \(A\) and \(B\) be the total sign and the permutation sign. Inclusion-exclusion on the events that an axis is fixed *and* positively signed gives
\[
\Pr(E)=\sum_{k=1}^n\frac{(-1)^{k+1}}{2^k k!}.
\]
If the base permutation is not the identity, there is a sign on a nonfixed axis that can be toggled without changing \(E\), so its signed contribution cancels. At the identity axis permutation all sign patterns except the all-negative pattern lie in \(E\). Hence
\[
\sum_{g\in E} A(g)=\sum_{g\in E} A(g)B(g)=(-1)^{n+1}.
\]
For the permutation-sign sum use the same inclusion-exclusion, weighted by permutation sign. Permutations fixing the chosen \(k\) axes cancel in pairs if \(n-k\ge2\); only \(k=n-1,n\) remain. For the ninth rung, \(|E|=151\), the total-sign and mixed-sign sums are both \(-1\), and the permutation-sign sum is 7. The four counts for \((A,B)=(+,+),(+,-),(-,+),(-,-)\) are therefore \(39,36,40,36\). These counts are purely finite group statements before applying any prime-distribution theorem.
