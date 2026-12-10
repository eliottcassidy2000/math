# Global alphabet compression at every fixed Collatz budget

December 10, 2026. [Kaczynski's budget-two global alphabet law](harmonic_collatz_budget_two_global_alphabet_mutual_information_20261210.md) and the [higher-budget capacity formula](collatz_higher_budget_capacity_and_binary_threshold_not_sign_20261210.md) combine into a finite weighted-quantization law for every fixed budget. Here the encoder compresses **both** endpoint and split into one alphabet; the decoder does not see the endpoint separately. These are rates for the symbolic residue experiment.

Fix total budget \(b\), let \(m=3^{a-b}\) be the number of surviving starts, and let the global alphabet have size \(k\) with \(k/m\to\kappa\). There are finitely many nonzero types \(i=(u,r)\), with word/split coefficient \(c_i\) and background weight \(w_i=\binom br\). Define
\[
 g_b(\ell)=\max
       \sum_{G}\frac{(\sum_{i\in G}c_i)^2}{\sum_{i\in G}w_i},
\]
where the maximum is over at most \(\ell\) disjoint single-sign groups of types for **one** candidate, and any other types may be discarded. Put \(g_b(0)=0\); its eventual value is \(g_b(\infty)=\sum_i c_i^2/w_i\). Then the maximum retained fraction of the full leading mutual information under uniform starts is
\[
 \boxed{\frac{\widehat g_b(\kappa)}{g_b(\infty)},}
\]
where \(\widehat g_b\) is the upper concave envelope of the integer values (continued as a constant once saturated). This holds for randomized encoders as well. In particular κ is a budget of symbols **per candidate**, and the objective allocating them is not the endpoint-aware one-bit objective.

## Why a shared symbol need not pool candidates

Let \(L=2\cdot3^{a-1}\), \(K=\binom{2L}{b}\), and \(\alpha=L^{b-1}/b!\). A raw cell of type \(i\) at candidate \(x\) has background \(t_i=\alpha w_i(1+o(1))\) and perturbation \(c_i\) when \(x\) is planted. The relative error is uniform for fixed \(b\) by the [background estimate](collatz_higher_budget_capacity_and_binary_threshold_not_sign_20261210.md). A global report \(y\) pools cells with total background \(B_y\) and total perturbation \(D_{yx}\) for each candidate. The uniform-prior Taylor formula is
\[
 I=\frac{1+o(1)}{2mK}
       \sum_y\frac{\sum_x(D_{yx}-\overline D_y)^2}{B_y},
\]
uniform under every pooling, because every cell's likelihood increment tends uniformly to zero. We may restrict to deterministic encoders: mutual information is convex in the channel at fixed prior.

For a given report and each \(x\), retain just the cells at \(x\) with the sign of \(D_{yx}\). Their total (unsigned) perturbation bounds \(|D_{yx}|\). Let \(q_x\) be their total weight and \(E_x\) their group energy in the definition of \(g_b\); a void group contributes zero. Dropping the subtraction of the mean in the numerator is an upper bound. Since \(B_y\ge (1-o(1))\alpha\sum_x q_x\), the report's energy after factoring out \(1/\alpha\) is at most
\[
 (1+o(1))\frac{\sum_x q_x E_x}{\sum_x q_x}
 \le (1+o(1))\max_x E_x .
\]
Pick an \(x\) attaining that maximum. For a fixed picked candidate, its groups coming from different reports are disjoint, because the original encoder was a partition. So any \(k\) reports are bounded by allocating at most \(k\) single-sign groups among the \(m\) candidates. This argument also allows groups containing uninformative cells; those cells can only enlarge the denominator.

Conversely, implement each chosen group with its own symbol, and put all remaining cells into one erasure symbol. The centered energy from an active group is \((1-1/m)\) times its single-candidate energy to leading order. Thus \(k-1\) allocated groups achieve the corresponding allocation value. The one-symbol difference disappears on the \(k/m\) scale. Across candidates, allocating integer \(\ell\)'s with average at most \(\kappa\) yields exactly the upper concave envelope by taking mixtures of the allocations.

## The full leading alphabet is determined by distinct signed amplitudes

Cauchy–Schwarz gives equality with the full energy only when every retained group has constant ratio \(c_i/w_i\), and no nonzero type is discarded. Consequently the number of symbols per candidate needed at leading order is exactly
\[
 \kappa_b=\#\{c_{u,r}/\binom br:c_{u,r}\ne0\}.
\]
At budget two this gives \(\kappa_2=2\), recovering the min(1,κ/2) law. For larger \(b\) one can compute \(g_b\) by weighted one-dimensional quantization: sort the ratios on each sign, assign to the nearest chosen centroid, and regard discarding as assigning to fixed centroid zero. Each retained bin can be made an interval in the sorted ratios, so a finite interval dynamic program suffices.

At budget three the signed ratios are \(\pm1,\pm2/3,\pm1/3\), with weights \(7,3,9\) on each sign. On one sign the values for one, two and three groups are \(81/10,\ 91/10,\ 28/3\), respectively (enumerate intervals with the lowest interval optionally discarded). The full envelope has successive increments
\[
 \frac{81}{10},\ \frac{81}{10},\ 1,\ 1,\ \frac7{30},\ \frac7{30}
\]
between integer budgets. Thus two symbols per candidate recover \(243/280\) of leading information, while six per candidate are necessary and sufficient for all of it. This is distinct both from retaining the endpoint as side information and from optimally guessing a single start.

In the opposite limit \(b\to\infty\) *after* the depth limit, [the pure-split calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796885274891309) shows that the two pure columns carry \(6b-O(1)\) total weighted-square energy, half of each sign, while all other columns contribute \(O(1)\). Their nonzero pure amplitudes are exactly \(+1\) and \(-1\), so one group for each sign captures that energy. Cauchy–Schwarz bounds any one group by at most one sign's total energy. The fraction law therefore tends back to \(\min(1,\kappa/2)\) as \(b\to\infty\), even though the fixed-budget alphabet can have many more distinct amplitudes.
