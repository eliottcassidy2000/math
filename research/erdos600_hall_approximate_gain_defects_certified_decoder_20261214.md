# Certified sparse Hall approximations from a few exact gain defects

The [self-marking sparse Hall decoder](https://github.com/eliottcassidy2000/math/blob/774a4aa89dfe74cfb953857f053e85f94d00dc48/research/erdos600_hall_find_unmarked_gain_and_parity_defects_fpt_20261214.md) charges every inconsistent chord, even a tiny discrepancy. Fix any positive rational candidate gauge \(\mu_v\), and keep k exceptional two-parent exit rows exactly. One can replace all other rows by gauged-consistent rows, certify the **best uniform perturbation bound from this gauge and these marks** by a linear program, then invoke the [marked FPT decoder](https://github.com/eliottcassidy2000/math/blob/21f5b70e621932791d1865e0ca63e926af92b396/research/erdos600_hall_unequal_exit_fpt_marked_gain_defects_20261214.md) on the proxy. No smallness of the preserved k defects is assumed.

In physical coordinates let row e=uv have positive coefficients \(c_{eu},c_{ev}\). Put \(g_{ev}=\mu_v c_{ev}\). On an unmarked row choose a common gauged coefficient \(s_e\); its two new physical coefficients are \(s_e/\mu_u,s_e/\mu_v\). Choose \(s_e\) in the closed interval between the two original gauged coefficients, since moving any exterior choice into that interval improves both errors. If the resulting matrix is \(E'\), its true induced norm difference in the physical \(\ell^1\) source norm is exactly
$$
\|E-E'\|_{1\to1}=\max_v \mu_v^{-1}\sum_{e\ni v,\ e\ {\rm unmarked}}|g_{ev}-s_e|.
$$
The upper bound is the triangle inequality and equality is witnessed by the worst column. On the stated intervals the absolute values are affine, so minimizing this bound is an ordinary linear program with one variable per unmarked row and a common upper bound on the normalized column loads. This optimizes the error certificate, not necessarily the error of the eventual decoder.

Write \(\varepsilon\) for that smallest column bound and \(h(E)=\min_{\|x\|_1=1}\|Ex\|_1\). Then \(|h(E)-h(E')|\le\varepsilon\), because all trial inputs have objective discrepancy at most \(\varepsilon\). An exact optimizer for the proxy, evaluated with the true exits, has leakage at most \(h(E)+2\varepsilon\). For full-output amplification with inside coefficient \(a>0\), simply invert the interval
$$
a+\max(0,h(E')-\varepsilon)\ \le\ 1/C(E)\ \le\ a+h(E')+\varepsilon .
$$
Replacing unmarked rows does not change their supports or the graph's parity transversal. With the original k marked rows and any supplied t-vertex parity transversal, the exact proxy decoder thus costs a function of (k,t) times polynomial time.

Independent midpoint replacement can overcharge the most congested parent. The linear program instead assigns each mismatch between its two endpoints and optimizes the worst total, retaining the actual error-routing geometry. This is a certified approximation for the compact sparse Hall interface; it does not optimize over gauges or mark sets, nor settle Erdős #600.
