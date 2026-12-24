# A power saving for the score-only planted-path observer

For a uniform labeled tournament, let Z=H/E[H]−1 be the planted-path likelihood offset and P the degree-two Walsh part. Observing the sum of squared scores is equivalent to observing P. Write E_4 for the degree-four Walsh part and R for the degrees at least six. The [exact uniform Walsh bound](https://github.com/eliottcassidy2000/each-problem/commit/9f0a68ce37f30c084df1978ad75c44dbb35dec38) gives ||E_4||_2=O(n^−1) and E[R²]=O(n^−3). The gap between the full and score-only total variations satisfies

    0 ≤ TV_full − TV_score = O(n^(−7/5) (log n)^2).

This quantifies the [earlier little-o(n^−1) threshold argument](https://github.com/eliottcassidy2000/each-problem/commit/4201523e4d8b9f8d1b14614570a4782e52293266). The exponent is not claimed sharp.

## Uniform score-band estimate

Set F=sqrt(n/2)P. In incidence coordinates it is the multilinear quadratic form
    −sqrt(n/2) X^T(B^TB−2I)X / [n(n−1)]
with independent fair edge signs X. Replace each sign by a standard Gaussian. Conditionally on the other coordinates, F has the form A+X_i L_i, where L_i is a linear combination of O(n) independent centered inputs with coefficients O(n^−3/2). Uniformly over the partial replacements, E[L_i^4]=O(n^−4). Sign and Gaussian agree through their third moments, zero for the odd ones. Taylor expansion to third order gives expectation error O(n^−4 ||h''''||∞) for one replacement and O(n^−2 ||h''''||∞) in total, for every smooth test h.

The Gaussian F is a scaled difference of two independent chi-squares: the eigenvalues of B^TB−2I are n−2 of multiplicity n−1 and −2 on the remaining space. The coefficient of the first chi-square in F has magnitude comparable to n^−1/2. The chi-square with n−1 degrees of freedom has maximum density O(n^−1/2) by its Gamma density formula and Stirling; scaling gives density O(1). Convolution with the independent other term does not increase the density bound. Majorize an interval of length δ by a smooth function supported in its ε enlargement with fourth derivative O(ε^−4). Set ε=n^−2/5. Uniformly over the band center,

    Pr(F in an interval of length δ) = O(δ+n^−2/5).

## The sign-test loss

As in the earlier argument, on disagreement between sign(Z) and sign(P) the absolute likelihood offset and |P| are at most |E_4|+|R|. The TV gap is bounded by E[|Z| on disagreement]. Choose τ=C(log n)^2/n. Bonami's [hypercube inequality](https://www.numdam.org/articles/10.5802/aif.357/) gives ||E_4||_p≤(p−1)^2||E_4||_2. With p a suitably large constant times log n and C large enough, Pr(|E_4|>τ/2)≤n^−10. On that event the loss is negligible by Cauchy–Schwarz with E_4 and R. On its complement, if |R|>τ/2, the loss is at most 2E[|R| 1{|R|>τ/2}]≤4 E[R²]/τ. In the remaining case a sign disagreement requires |P|≤τ and |Z|≤τ. The band estimate costs O(τ(sqrt(n)τ+n^−2/5))=O(n^−7/5(log n)^2), dominating the other terms. This proves a quantitative information loss bound, not exact sufficiency on named boards.

The [Plasma block concentration lemma](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L638-L680) controls omitted block boundaries separately from a martingale. The analogous separation here is the narrow score band versus the Walsh tail, not a transfer of the probability estimates to Collatz.
