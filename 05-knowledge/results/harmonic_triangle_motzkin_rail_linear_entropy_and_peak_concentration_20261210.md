# The triangle-substitution rail has a sharp entropy constant

[Shannon's central-factorial Motzkin model](https://github.com/eliottcassidy2000/math/commit/0d698da864580c0b952412f3a69e8a4eae144138) counts the Hamiltonian paths \(h_k\) after \(k\) directed-triangle substitutions from a singleton. Its exact linear asymptotic term is
\[
\boxed{\ \log h_k
=2k\log k-2k\log\log k+(2\log2-2)k+o(k).\ }
\]
Equivalently \(\log((2k)!/h_k)=2k\log\log k+o(k)\). All logarithms here are natural.

Under the probability measure on the Motzkin walks proportional to their integer weights, write \(J\) for the peak height and \(D\) for the number of up-steps. Then
\[
 J\sim \frac{2k}{\log k},\qquad D-J=o_{\mathbb P}(k/\log k).
\]
For any fixed positive relative tolerance, the probabilities of violating these assertions are exponentially small in \(k\). Also, for every fixed \(\eta,\epsilon>0\), the probability that at least \(\epsilon k\) steps lie below \((1-\eta)J\) is exponentially small. This last statement treats the weighted walk model itself; it does not assert a separate natural bijection between individual walks and Hamiltonian paths.

## Why the number of meaningful skeletons is subexponential

At height \(j\) the largest level weight on a walk of peak \(j\) is at most \((j+3)^2\), and a down-step weight at height at most \(j\) is at most \(6j^3\). A walk with \(d\) rises and the same number of falls thus has weight at most
\[
6^d(j+3)^{2k-d}.
\]
The sector \(d\ge k/\sqrt{\log k}\) is negligible: even multiplying by \(3^k\), its log weight is at most \(2k\log k-k\sqrt{\log k}+O(k)\). In the complement \(6^d=\exp(o(k))\), and there are only \(\exp(o(k))\) such walks, by choosing their at most \(2k/\sqrt{\log k}\) nonlevel positions and their directions. Both bounds are uniform. Thus the exponential-scale optimizer is given by maximizing simply
\[
(2k-j)\log(j+3),\qquad d\ge j.
\]

Writing \(x=j+3\), the continuous maximum has \(x(1+\log x)=2k+3\). Hence \(j=(2+o(1))k/\log k\), and \(\log(j+3)=\log k-\log\log k+\log2+o(1)\). Substitution gives
\[
(2k-j)\log(j+3)=2k\log k-2k\log\log k+(2\log2-2)k+o(k).
\]
The matching lower bound is one concrete excursion: ascend to \(j=\lfloor 2k/\log k\rfloor\), spend all \(k-2j\) horizontal steps there, and descend. Its descent weight has logarithm \(3\log(j!)+O(j)\), and its horizontal weight has logarithm \(2(k-2j)\log j+O(k/j)\). By Stirling the two are \((2k-j)\log j+o(k)\) together, as required.

## Concentration rather than a single extremal example

At \(j=\alpha k/\log k\) for fixed \(\alpha>0\), the remaining linear term after the first two large terms is \(k(2\log\alpha-\alpha)\). It is strictly maximized at \(\alpha=2\). Uniform exponential separation outside any fixed interval around 2 follows by unimodality and comparison at its endpoints. The subexponential skeleton bound transfers that separation to the weighted model.

On the peak window, an excess of at least \(\epsilon k/\log k\) rises over the attained peak replaces \(j\) by \(d\) in the exponent, losing at least \((\epsilon+o(1))k\) in log weight. This proves the \(D-J\) assertion with exponential tails. Finally any fixed fraction of horizontal steps below \((1-\eta)j\) has weights smaller by a fixed factor relative to \((j+3)^2\), losing another positive multiple of \(k\). The total number of nonhorizontal steps is already \(o(k)\) with overwhelming weight, so the same applies to the full path. This determines not only how high the ternary walk goes, but where its dominant weight is spent.
