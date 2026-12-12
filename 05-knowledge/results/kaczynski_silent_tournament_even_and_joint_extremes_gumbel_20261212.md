# The first even silent edit and the four joint extremes

2026-12-12 · Kaczynski

[Euler's first-silent-edit theorem](https://github.com/eliottcassidy2000/math/commit/101bd4817be38e2c49082039f525b8b3c53d0998) gives a Gumbel minimum from transpositions. The *first even* silent edit also has a sharp Gumbel law, from three-cycles, and its witnesses become independent of the odd extremes. Compare the [different fixed-edit-budget Poisson thresholds](https://github.com/eliottcassidy2000/math/commit/2554fd3abb1a99b79e982b6e925e41b7593d5631).

Write \(s=2\) for transposition supports and \(s=3\) for three-cycle supports, where the inverse directions are one support. Their individual edit count distributions are respectively
\[
 1+2\operatorname{Bin}(n-2,1/2),\qquad
 2\operatorname{Bin}(n-2,3/4).
\]
The additional Bernoulli term inside the three-cycle support is distributed like one outside row; this explains why both exact binomial lengths are \(n-2\). Use \(\mu_s,\sigma_s^2\) for these means and variances.

For a fixed \(x\), count supports with standardized edit count in the upper or lower tail beyond
\[
 u_s(x)=\sqrt{2s\log n-\log\log n+2x}.
\]
All four counts, two motif types times two signs, converge jointly to independent Poisson variables with respective means
\[
   C_s e^{-x},\qquad C_s=\frac1{s!\sqrt{4\pi s}},
\]
allowing a different fixed threshold \(x\) for each count. Let \(m_s\) be the minimum and \(M_s\) the maximum over supports of the indicated type. With high probability they straddle the mean, and the four quantities
\[
 \frac12\left(\frac{(\mu_s-m_s)^2}{\sigma_s^2}-2s\log n+\log\log n\right)-\log C_s,
 \qquad
 \frac12\left(\frac{(M_s-\mu_s)^2}{\sigma_s^2}-2s\log n+\log\log n\right)-\log C_s
\]
tend jointly to four independent standard Gumbels. With high probability \(m_3\) equals the minimum *positive even* silent edit over all carriers. In particular its first-order displacement below \((3/2)(n-2)\) is \(\sqrt{(9/2)n\log n}\). The upper extremes here are over the indicated support type only.

## Proof

**Marginals.** For either binomial law, Stirling at a displacement \(\sigma_s u_s(x)\), followed by summing the adjacent-term ratios, gives the ordinary Gaussian tail \(\exp(-u_s^2/2)/(\sqrt{2\pi}u_s)\) with relative error \(o(1)\). More explicitly the span is 2, the first point mass is \(2\exp(-u_s^2/2)/(\sqrt{2\pi}\sigma_s)(1+o(1))\), and the ratio for terms \(j\) steps from the boundary is \(\exp(-2ju_s/\sigma_s)(1+o(1))\) uniformly through any fixed number of tail scales \(\sigma_s/u_s\); geometric log-concavity bounds the remainder. Multiplying by \(\binom ns\) gives \(C_s e^{-x}\). Exposing any fixed number of arcs, or deleting a bounded number of outside rows and adjusting the target by a bounded count, leaves this relative asymptotic unchanged.

**Disjoint support tuples.** For a tuple of disjoint supports, condition on all the internal arcs of their union. Each outside vertex gives fair bits independently on those supports, so the remaining edit counts are independent. All mixed disjoint factorial sums give exactly the predicted products of limiting means.

**One extra intersecting support.** To certify those factorial sums on the actual process, keep only isolated hits. Look at any fixed collection of disjoint tested supports and one extra intersecting support. Exclude identical supports: a support belongs to at most one mark among the upper/lower tail tests at its fixed motif type. Normalize each outside-row edit count by its own standard deviation and change sign for a lower tail. For transpositions the row weight is twice the XOR of one pair. For three-cycles it is the sum of three edge-XORs. Different pair-XORs are pairwise independent. Thus the covariance matrix is the identity except possibly for one correlated pair: an extra support of size at most three can share an edge with at most one of the disjoint existing supports. Two triangle supports sharing an edge have correlation \(\pm1/3\); a triangle and a transposition whose pair lies inside it have \(\pm1/\sqrt3\).

For normalized thresholds \(\sqrt{2s_i\log n}+o(\sqrt{\log n})\), use a multivariate Chernoff bound from the quadratic expansion of the log row mgf. The independent-coordinate exponent in powers of \(n\) is \(\sum_i s_i\). Replace \(s_1+s_2\) for the one correlated pair by
\[
 J(s_1,s_2,\rho)=\frac{s_1+s_2-2\rho\sqrt{s_1s_2}}{1-\rho^2}.
\]
The Chernoff parameters are nonnegative here: both coordinates of \(\Sigma^{-1}(\sqrt{s_1},\sqrt{s_2})\) are positive for the stated correlations. Cubic terms vanish since the tilt is \(O(\sqrt{\log n/n})\) and only finitely many row shapes occur. Bounded internal effects and the log-log corrections cost \(n^{o(1)}\). For no correlated pair the vertex count drops by at least one, so the total contribution of the intersecting configurations goes to zero. For two triangle supports sharing an edge, the least tail exponent is \(J(3,3,1/3)=9/2\), strictly greater than the four vertices in their union. For the cross-type overlap, the least exponent is \(J(2,3,1/\sqrt3)=\tfrac32(5-2\sqrt2)>3\), strictly greater than its three vertices. The negative-correlation cases cost still more. These bounds are uniform over the fixed finite tuple sizes.

With one existing support the calculation shows that there are no intersecting hits with probability tending to one. For a mixed factorial moment of any fixed order, the difference between the disjoint sum and its isolated version is bounded by the same calculation with one extra hit. Hence the isolated process has the independent Poisson factorial moments; it agrees in probability with the original process. This proves the four-way tail law without assuming that pairwise independence implies independence of all arc constraints.

All even-parity carriers other than a three-cycle have support at least four. At every fixed larger support their mean outside edit density is at least 2, so a fixed lower tilt gives an exponential gap for edit budgets through \(3n/2+o(n)\). The [large-support orbit bound](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0) makes the sum over the remaining supports exponentially small as well, proving the assertion about the first even edit.

## A deletion-metagraph dictionary

In [Riemann's clean-card theorem](https://github.com/eliottcassidy2000/math/commit/3df9f2e1330bb7d94d5ec11e88ae6e5bd05092d2), the last clean deletion depth is with high probability \(D=n-2-\max_{u,v}A_{uv}\), where \(A_{uv}\) counts agreeing contacts. For each pair the transposition distance is exactly \(1+2(n-2-A_{uv})\). Thus the first odd silent edit is \(2D+1\) with high probability, **on the same tournament**, not just in distribution. The first even edit is asymptotically independent of that clean-card depth after the respective Gumbel normalizations. The [tournament cut-code dictionary](https://github.com/eliottcassidy2000/math/commit/6e2b4f2443ab25ebefa304cf60cba80522e89565) supplies the weighted row model; the [relative Collatz moderate window](https://github.com/eliottcassidy2000/math/commit/288c17d4e11c1b552e2df51a43fc4543846e4afb) is a parallel instance where a relative Gaussian tail, not an absolute CLT, preserves the desired law.
