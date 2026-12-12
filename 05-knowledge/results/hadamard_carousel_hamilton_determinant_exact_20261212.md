# The carousel maximizes the balanced Hamilton determinant exactly

The remaining scalar-envelope gap in the [C4/C8 calculation](littlewood_carousel_hamilton_c4_c8_spectral_envelope_20261212.md) closes. The key is that the matrix rearrangement in [Fang–Huang, Section 3 of arXiv:2608.06238](https://arxiv.org/html/2608.06238v1#S3) controls **every even absolute skew moment**, not just the multiples of four in their directed-cycle headline.

## Every even absolute moment, at finite order

Let \(A\) be a real \(n\times n\) skew matrix with entries of magnitude at most 1. Write \(T_n\) for the transitive skew-sign matrix. For each integer \(m\ge1\),
\[
\operatorname{tr}|A|^{2m}\le \operatorname{tr}|T_n|^{2m},\qquad |A|=(A^\top A)^{1/2}.
\]
To see this, let \(L_n\) be Fang–Huang's rearrangement matrix \(K_n\). Section 3, Lemma 3.3 gives \((Ax)^*\prec L_n x^*\) for sign matrices, where \(*\) rearranges absolute coordinates and \(\prec\) is weak majorization. It holds throughout the skew box: express \(A\) as a convex combination of sign matrices and use convexity of every sum of the \(r\) largest absolute coordinates. Lemma 3.2 permits iteration to get \((A^m e_j)^*\prec L_n^m e_1\) for **all** integers \(m\ge1\). Squaring the Euclidean norms and summing gives an upper bound \(n(L_n^{2m})_{11}\). Their signed-permutation comparison in the proof of Theorem 1.4 gives \(L_n^2\) orthogonally conjugate to \(-T_n^2\), with the conjugacy fixing \(e_1\). All diagonal entries of \((-T_n^2)^m\) are equal by the signed cyclic shift. Thus the upper bound is exactly \(\operatorname{tr}|T_n|^{2m}\). The argument works for odd \(m\) because the quantity compared is \((A^m)^\top A^m=(-A^2)^m\), not the signed trace of \(A^{2m}\).

## Graphon and determinant

A bounded real skew kernel on a probability space is a Hilbert–Schmidt operator \(K\). Apply the matrix inequality to weighted conditional-expectation step approximants (or to equal-size blowups of rational step weights, followed by continuity in the weights). For a usual graphon on \([0,1]\), dyadic conditional expectations directly give equal blocks. Their diagonal blocks are zero by skew symmetry. The step operators converge in Hilbert–Schmidt norm, so their powers \((-K^2)^m\) converge in trace norm: first use the product inequality for two Hilbert–Schmidt factors, then telescope the \(m\)-th powers. Fang–Huang's cotangent spectrum for \(T_n/n\), paired at opposite signs, gives
\[
\operatorname{tr}(-K^2)^m\le 2\sum_{j\ge1}\left(\frac{2}{(2j-1)\pi}\right)^{2m}.
\]
In particular the norm is at most \(2/\pi\), by taking \(2m\)-th roots as \(m\to\infty\).

For \(|t|\le1\), the determinant logarithm is an absolutely convergent **positive** sum of exactly the needed absolute moments:
\[
\log R_K(t)
=\frac12\log\frac{\det(I+t^2(-K^2))}{\det(I-t^2(-K^2))}
=\sum_{j\ge0}\frac{t^{4j+2}}{2j+1}\operatorname{tr}(-K^2)^{2j+1}.
\]
Here the square-root convention matches \(R_K(t)=\exp(2\sum_i\operatorname{atanh}(t^2s_i))\) for one \(s_i\) per real rotation plane. The balanced carousel realizes the whole cotangent-limit spectrum by its odd Fourier harmonics. Euler's cosine and hyperbolic cosine products now give the exact bound
\[
R_K(t)\le \frac{\cosh t}{\cos t},\qquad |t|\le 1.
\]
At any fixed nonzero bias, equality forces equality term by term, hence \(\|K\|=2/\pi\) by the same root limit. In the balanced class the [sharp norm equality classification](kaczynski_balanced_tournament_cotangent_extremizer_and_carousel_graphon_20261212.md) then identifies the uniform carousel (up to the measure-space equivalence of that result). The inequality itself needs no balance; balance is used for this classification and in relating \(R_K\) to the established Hamilton limit. This is an extremum for the determinant profile, not a claim that arbitrary finite dense sequences converge to it.
