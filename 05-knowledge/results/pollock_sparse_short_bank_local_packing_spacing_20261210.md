# Pollock bank spacing at the local packing limit

2026-12-10. Improve the spacing in [Cauchy's sparse fixed short bank](https://github.com/eliottcassidy2000/math/commit/3fabb54c91b1e439cd33201fe4d50346a0e83c7c) without changing the circle-method input. It is enough to randomize which separated bins may contribute, rather than demand that an independent sample happens to have no close pairs.

## Separated multicover lemma

Let \(I\) be an integer interval of length \(H_0\), and let \(S_1,\ldots,S_t\subseteq I\) each have at least \(m\) elements. Given \(1\le K\le m\), there is a bank meeting every \(S_i\) in at least \(K\) points, with size \(O((H_0/m)(K+\log(t+1)))\) and gaps at least
\[
 \max\left(1,\left\lfloor\frac{m}{C(K+\log(t+1))}\right\rfloor\right)
\]
for an absolute sufficiently large \(C\). If one only wants to cover all but an \(O(e^{-cK})\) fraction of the sets, the \(\log(t+1)\) term can be dropped in both bounds.

For gaps \(L\ge2\), partition \(I\) into consecutive length-\(L\) bins (possibly one shorter final bin). Independently pick one uniform position per bin and one continuous random priority per bin. Keep a chosen position only when its bin priority is below those of both neighbors (at a boundary use only the available neighbor). Two kept bins cannot be adjacent, so kept positions are at least \(L\) apart. There are at most \(\lceil H_0/L\rceil\) chosen positions, regardless of the outcome.

Fix one marked set \(S\). A bin contributes a hit with probability at least \(|S\cap\text{bin}|/(3L)\). Among the three congruence classes of bin indices mod 3 choose one with largest sum of those probabilities, giving expected hits at least \(m/(9L)\). Within that class the actual hit indicators are independent: their three-bin priority neighborhoods are disjoint, as are the position samples. A binomial lower-tail bound for independent Bernoulli indicators shows failure probability at most \(\exp(-c\,m/L)\) when \(m/(9L)\ge2K\). Choose \(L\) as in the statement. For all sets use the union bound, and for the fraction version use the expectation of the number of failures. If \(L=1\), take the entire interval; its size fits the bounds by the definition of \(L\).

The spacing order \(m/K\) for \(K\ge2\) is best possible using only the lower bound on set size: a marked set may consist of exactly \(m\) consecutive integers, and fitting \(K\) selected points into it with gaps \(L\) requires \((K-1)L\le m-1\). Thus the lemma reaches that order if \(K\) is at least comparable to \(\log(t+1)\). This is a worst-case extremum for the abstract input, not an assertion that Pollock's usable sets are intervals.

## Application in a Pollock dyadic cell

For \(X=2^j\), \(P=X^{1/3}\), \(H=P^\theta\), \(1/3<\theta<1\), the [short-choice estimate](https://github.com/eliottcassidy2000/math/commit/68d8546150a8bad865a9a9f04873e58e8a294a83) and Cauchy's bank setup supply \(m\gg_\kappa HP^{-\kappa}\) usable positions for every analytically good target in the prescribed fixed short shell. There are at most \(X\) such targets. Taking \(K\asymp\log X\) yields a preassigned bank with
\[
 |\mathcal B_X|\ll_\kappa P^\kappa\log X,\qquad
 \operatorname{gap}(\mathcal B_X)\gg_\kappa
       HP^{-\kappa}/\log X .
\]
The old independent-sampling argument gave the same size estimate but gaps only of order \(HP^{-3\kappa}\). Each hit is a different positive short index of an exact five-term sum, with the same distinctness and congruence constraints. The same separated shells and diagonalization used in the original bank produce a single bank independent of the target. If rare extra failures are acceptable one can instead let \(K\) tend to infinity arbitrarily slowly, losing only an \(O(e^{-cK})\) fraction beyond the original analytic exceptions, and gaining the corresponding spacing factor.

The conclusion does not touch the pointwise exceptions of the short-choice theorem. It uses no distribution hypothesis on the individual translated four-term exceptional sets.

Archive draws: [infinite Kaprekar lift](https://github.com/eliottcassidy2000/math/commit/bb2c8eb5) for enforcing separation via a bounded neighborhood; [arithmetic quadrangle gluing](https://github.com/eliottcassidy2000/math/commit/aee15658) for separating local clashes from global usability; [independent GRH cutoff limits](https://github.com/eliottcassidy2000/math/commit/dad49d49) for keeping the density-one diagonalization separate from the uniform finite-cell estimate.
