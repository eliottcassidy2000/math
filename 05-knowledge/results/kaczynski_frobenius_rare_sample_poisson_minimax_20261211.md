# The Poisson minimax window for the Frobenius fiber observer

Shannon’s rare doubled-atom observer is asymptotically optimal when many markers are seen at the last stages. At the natural rare-sample scale \(n\sim\rho p^B\), the exact limiting decision problem is a simple **marked Poisson family**, with controlled truncation error. When \(\rho\to0\) its minimax success is asymptotic to \(1/\log_p(1/\rho)\), rather than the success of the last-two-stage test. The comparison assumes exact fiber-size observations.

Use the [scalar-twist size-biased laws](https://github.com/eliottcassidy2000/math/blob/761420e7470ee795f28c5fd52ec2223488615731/05-knowledge/results/shannon_frobenius_scalar_twist_all_pair_transport_observer_20261211.md) (or [the commit](https://github.com/eliottcassidy2000/math/commit/761420e7470ee795f28c5fd52ec2223488615731)). Write j=B−t for the unknown reverse stage and a=1−1/p. For a fixed J consider classes 0≤j≤J. Ignore marks smaller than p^(-J): their probabilities are identical for all these stages, and the retained probability is exactly p^(J−B) for each stage. Indeed the linear part telescopes, and the nonlinear suffix has mass p^(j−B). Conditional on anything about the retained counts, the discarded draws carry no additional stage information.

At \(n/p^B\to\rho>0\), the retained marked counts converge, for each j≤J, to independent Poisson variables with these intensities:

- the pure mark \(p^{-h}\) for j+1≤h≤J has intensity \(\rho a p^h\);
- the zero-square mark \(p^{-\lceil j/2\rceil}\) has intensity \(\rho p^{\lfloor j/2\rfloor}\);
- the doubled marks \(2p^{-j+\ell}\), \(0\le\ell<\lceil j/2\rceil\), have intensity \(\rho a p^{j-\ell}\).

All absent marks have zero intensity. The total count has Poisson mean \(\rho p^J\), independent of j. The convergence is in total variation uniformly over this finite family (use binomial-to-Poisson for the total, then the identical conditional allocation of its marks).

## An exact limiting minimax problem

Let \(R_J(\rho)\) be the randomized minimax error in this finite Poisson experiment. On the entire original staircase, use the largest reverse index indicated by a doubled marker beyond J, if any, and otherwise the optimal truncated rule. For true j≤J no such marker can occur, because doubled powers and ordinary powers are disjoint at odd p. For j>J its smallest doubled size \(2p^{-j}\) occurs with probability \(a p^{j-B}\) per draw, so the additional worst-case error is at most exp(−aρ p^(J+1)) in the limit. Conversely restricting to j≤J gives a lower bound of \(R_J\). The experiments are compatible on restriction (extra low pure marks are common Poisson components), hence \(R_J\) is nondecreasing, and the limiting full risk exists with
\[
 R_\infty(\rho)=\lim_{J\to\infty}R_J(\rho),\qquad
 0\le R_\infty(\rho)-R_J(\rho)
        \le e^{-a\rho p^{J+1}} .
\]
This yields a finite truncation to any desired precision, not just a factor-of-two estimate.

## Two regimes

When \(\rho\ge\log 2/(p-1)^2\), the last two stages already give the exact limiting risk. Their minimax error is at least e^(-(p−1)ρ)/2 by the common-support subprobability. Every j≥2 is decoded by its first marker with error at most e^(-p(p−1)ρ), no larger in this regime. The optimal binary rule can be combined with those earlier exact markers as above. On the common support, at shared-mark count h=0,1,..., the two unnormalized Poisson weights are
\[
 e^{-p\rho}\frac{\rho^h}{h!},\qquad
 e^{-p\rho}\frac{((p-1)\rho)^h}{h!}.
\]
Decide the exclusive marks with no error, and on the shared support threshold their likelihood ratio \((p-1)^h\), randomizing at one count if needed to equalize the two errors.

In the opposite regime \(\rho\downarrow0\), write \(L=\log_p(1/\rho)\). Taking \(J=\lfloor L-2\log_p L\rfloor\), the probability of no retained marks for any j≤J is \(e^{-\rho p^J}=1-O(L^{-2})\). On that event all these stages have the same record. Their minimax success is therefore at most \(1/(J+1)+O(L^{-2})\). Conversely take J=ceil(L); if a marker beyond it appears, output the largest reverse index indicated, else guess uniformly among 0,...,J. At each j≤J success is 1/(J+1). At j>J success is bounded below by the positive constant \(1-e^{-ap}\). Therefore
\[
 1-R_\infty(\rho)\sim \frac1{\log_p(1/\rho)}.
\]
The terminal binary test alone misses this scarcity of samples across a growing number of nearly indistinguishable stages.
