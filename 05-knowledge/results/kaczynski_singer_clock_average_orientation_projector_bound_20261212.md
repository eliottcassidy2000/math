# A quantitative obstruction to sharing tournament orientations across Singer clocks

2026-12-12. [Euler's two-clock generation theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797039121870349) explains why exact directionality cannot be optimal for two distinct regular clocks. Averaging over *all* clocks gives a quantitative obstruction, without a character-table computation. On the nonzero points of \(\mathbb F_q^2\), with \(q\) odd, every fixed tournament has expected average orientation disagreement at least
\[
 \frac{(q^2-1)(q-1)^2}{4}
\]
when the regular Singer clock is chosen uniformly and its element is then chosen uniformly. No twists or cuts are allowed. A tournament tuned to a single clock has minimum just \((q^2-1)/4\). At \(q=9\) the averaged lower bound is 1280, versus the individual minimum 20; the proof does not claim equality of the averaged lower bound.

## An elementary multiplicity-one argument

Let \(G=GL_2(q)\) and \(C=\mathbb F_{q^2}^{\times}\) acting by multiplication. Use the adjoint for the bilinear trace pairing on \(\mathbb F_{q^2}\). Any linear map has the form \(g(x)=a x+b x^q\), with adjoint \(g^\dagger(x)=a x+b^q x^q\). If \(b=0\) these agree; otherwise conjugation by multiplication by \(b\), specifically \(b^{-1}g b\), gives \(g^\dagger\). Thus the adjoint anti-involution fixes every \(C\)-double coset as a set. It reverses convolution and fixes every bi-\(C\)-invariant function, so their convolution algebra is commutative. Its finite-group matrix blocks are the endomorphism algebras of the invariant spaces \(\rho^C\). Hence every complex irreducible \(\rho\) has \(\dim\rho^C\le1\).

Every irreducible contributing a nonzero \(C\)-invariant outside the trivial representation has dimension at least \(q-1\). If the standard unipotent group acts nontrivially, the diagonal group permutes its \(q-1\) nontrivial additive characters transitively, giving at least that many distinct weight spaces. If it acts trivially, its conjugates generate \(SL_2(q)\), so the representation factors through determinant. The norm map on \(C\) is surjective, so no nontrivial determinant character has a \(C\)-invariant.

## Average the projections on actual orientation signs

Ordered independent pairs are identified with \(G\) via ordered bases. Let \(f\) be the tournament's \(\{\pm1\}\)-valued sign function there, with \(f(gJ)=-f(g)\) for the basis swap \(J\), and normalize counting measure. It has zero mean and norm one. For one clock \(C'\), its averaging projector \(P_{C'}\) gives independent-edge disagreement
\[
 \frac{\#\{\text{unordered independent pairs}\}}2\,
       \bigl(1-\langle P_{C'}f,f\rangle\bigr).
\]
Average \(P_{C'}\) over conjugate clocks. The resulting central operator has scalar \(\dim\rho^C/\dim\rho\) on each irreducible. By the two elementary bounds above, its norm off constants is at most \(1/(q-1)\). Thus the independent edges alone contribute at least
\[
 \frac{(q^2-1)(q^2-q)}4\left(1-\frac1{q-1}\right).
\]
The antipodal pairs always contribute \((q^2-1)/4\), since the scalar \(-1\) in every clock exchanges those endpoints. Adding and simplifying gives the displayed result.

More sharply, for any fixed tournament and any \(0\le\eta<1\), the fraction of clocks on which the independent-edge error is at most \(\eta\) times half their count is at most \(1/((q-1)(1-\eta))\). This is Markov's inequality applied to the nonnegative projector energies. It separates mere impossibility of exact joint optimization from a quantitative statement about most clock choices.
