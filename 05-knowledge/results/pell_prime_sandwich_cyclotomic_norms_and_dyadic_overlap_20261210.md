# Cyclotomic norm pairs behind every prime-step Pell sandwich

December 10, 2026. The [prime-gap inverse](https://github.com/eliottcassidy2000/math/commit/1b81d4ace8b97366ab2162fe7d3f35bac0d88258) and [golden-norm first non-twin rail](https://app.slack.com/archives/C0CR5PHT4LR/p1796887083054809) sit in a single construction. Every prime Pell step has two opposite norms in a real cyclotomic field. Their **integral overlap is exactly dyadic**, and the local prime sieve has an explicit clock.

Fix an odd prime \(\ell=2r+1\). Put \(\zeta=e^{2\pi i/\ell}\), \(\theta=\zeta+\zeta^{-1}\), and \(K=\mathbb Q(\theta)\). Define the monic integral polynomials
\[
f(t)=N_{K/\mathbb Q}(t-\theta),\qquad g(t)=N_{K/\mathbb Q}(t+\theta).
\]
At centered input \(Y\), the two Pell factors at step \(\ell\) are exactly \(f(2Y)\) and \(g(2Y)\). Indeed a root of the first factor corresponds to \(\alpha=Y+\sqrt{Y^2-1}\) being a nontrivial \(\ell\)-th root of unity; a root of the other corresponds to \(-\alpha\) being a nontrivial \(\ell\)-th root. Both factors as polynomials of \(2Y\) are monic of degree \(r\). At \(\ell=5\) these are \(4Y^2\pm2Y-1\), the familiar golden pair. Both polynomials are irreducible over \(\mathbb Q\), since \([\mathbb Q(\theta):\mathbb Q]=r\): the full cyclotomic field is a quadratic extension of its real subfield.

## The integral overlap

The resultant and comparison quotient are
\[
|\operatorname{Res}(f,g)|=2^r,\qquad
\mathbb Z[t]/(f,g)\simeq\mathbb F_2[t]/(\overline f).
\]
For representatives \(1\le i,j\le r\) the sum of their real cyclotomic roots factors as
\[
(\zeta^i+\zeta^{-i})+(\zeta^j+\zeta^{-j})
=\zeta^i(1+\zeta^{j-i})(1+\zeta^{-i-j}).
\]
Here \(i+j\) is nonzero modulo \(\ell\), and \(j-i\) is zero exactly on the diagonal. The factors \(1+\zeta^a\) with \(a\not\equiv0\) are units, by \(\Phi_\ell(-1)=1\). Thus the product over all \(i,j\) is \(2^r\) times an algebraic unit; the product is rational, giving the absolute resultant. Since \(g\equiv f\bmod2\), multiplication by \(g\) on the rank-\(r\) lattice \(\mathbb Z[t]/(f)\) lands in twice that lattice. Its determinant has absolute value \(2^r\), so its image is exactly twice the lattice. This proves the quotient, not merely its size: it has precisely \(r\) elementary divisors of order two. The algebra itself records the action of the dyadic Frobenius: the distinct reductions of the \(\theta_i\) are indexed by \((\mathbb Z/\ell)^\times/\{\pm1\}\), and squaring multiplies that label by \(2\). If \(h\) is the order of \(2\) in this quotient group, the overlap is a product of \(r/h\) copies of \(\mathbb F_{2^h}\).

## Exact local count in each planar residue class

Fix \(Y=4n+\epsilon\) with \(\epsilon=1\) or \(3\). The latter is the hexagonal family. Write \(\nu_p\) for the number of input residues \(n\bmod p\) on which at least one of \(f(2Y),g(2Y)\) vanishes. Then
\[
\nu_p=\begin{cases}
0 & p=2,\\
2 & p=\ell,\\
\ell-1 & p\text{ odd},\ p\ne\ell,\ p\equiv\pm1\pmod\ell,\\
0 & \text{otherwise}.
\end{cases}
\]
At \(2\) both values are odd by the Pell recurrence. For \(p\ne2,\ell\), the roots of the product correspond to inverse pairs of elements \(\alpha\) of order \(\ell\) or \(2\ell\) with \(\alpha+\alpha^{-1}\in\mathbb F_p\). Frobenius must send \(\alpha\) to itself or its inverse, which occurs exactly for \(p\equiv\pm1\bmod\ell\). When it occurs, there are \(2(\ell-1)\) such \(\alpha\)'s, all non-self-inverse, giving \(\ell-1\) inputs. The map \(n\mapsto Y\) is bijective modulo any odd prime. In characteristic \(\ell\) the Pell product \((\alpha^\ell-\alpha^{-\ell})/(\alpha-\alpha^{-1})\) reduces to \((4(Y^2-1))^r\), giving just \(Y=\pm1\). This residue count was also replayed directly by the Pell recurrence for 610 odd prime pairs \(\ell\le31,\ p<300\).

In particular every prime-step pair is locally admissible, in both residue classes. Thus [Schinzel–Sierpiński Hypothesis H](https://pldml.icm.edu.pl/pldml/element/bwmeta1.element.bwnjournal-article-aav4i3p185bwm) would give infinitely many simultaneous prime values at each prime Pell step, even restricted to the hexagonal subfamily. That last conclusion is conditional. The norm formulas, integral comparison quotient, and local counts are unconditional.
