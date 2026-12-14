# A growing-field threshold for extra Grassmann precision reversals

The fixed-field transition for the [two-plane Grassmann image circuit](https://github.com/eliottcassidy2000/math/blob/2f84386da7963096cae69c80d92e987a271fe4c5/research/ramanujan_grassmann_circuit_fixed_gap_but_equal_norm_rank_20261214.md) has an [entropy location](https://github.com/eliottcassidy2000/math/blob/a577bc9a8478af96f24634b864c01d206c2c83f1/research/grassmann_circuit_entropy_transition_odd_field_precision_reversals_20261214.md) and an [explicit rounding shift at fixed field size](https://github.com/eliottcassidy2000/math/blob/f12b1868cd40ac075a0c0fd4a756482e68cdc8c3/research/grassmann_nonbinary_norm_transition_log_shift_and_rounding_20261214.md). Those estimates are not uniform as \(q\) grows. The critical growing-field behavior is a different limit, controlled by a shrinking band around the modal small orbit valuation.

An [independent growing-field calculation](https://github.com/eliottcassidy2000/math/blob/86815ad80610ada762e032b76a97885277d38cc5/research/weil_grassmann_circuit_growing_field_poisson_transition_20261214.md) obtains the same critical constant. The local Gaussian profile below also determines the leading coefficient of the reversal count.

**Theorem.** Let \(q=p^f\to\infty\) and let \(m\to\infty\) obey
\[
\lambda=\frac m q=\frac12\log m+\frac14\log\log m+C+o(1)
\]
for a fixed real \(C\). Set \(C_*=\tfrac12\log(4\sqrt{\pi})\). The original-minus-dual comparison is initially negative at its first nonzero field-sized read (modulo \(p^{2f}\)) and eventually positive. If \(C<C_*\), for all sufficiently large \(m\) this is its only reversal. If \(C>C_*\), the number of **additional** strict reversals is
\[
4\sqrt{(C-C_*)\lambda}+o(\sqrt\lambda).
\]
At \(C=C_*\) the additional count is \(o(\sqrt\lambda)\), without deciding its exact value. The statements apply also when every intermediate prime-power precision is read, with ties omitted. This is a finite comparison with a fixed marked bank for each \(m,q\).

## The two signs reduce to a local binomial probability

Use \(k=a-1\) at precision \(p^{fa}\), \(j=m-k\), \(H=q^{m-1}\), and \(t=q-1\). The [signed coefficient identity](https://github.com/eliottcassidy2000/math/blob/a577bc9a8478af96f24634b864c01d206c2c83f1/research/grassmann_circuit_entropy_transition_odd_field_precision_reversals_20261214.md) shows that for \(2\le k\le m-1\) the structural correction \(\mathcal D_k\) always favors the original chart. The other term has sign \((-1)^{m+k-1}\). In units of their common multiplier \(H/t\), their positive magnitudes are
\[
P_{m,k}=[z^k]\left((1+z/H)\frac{(1+qz)^m}{(1+z)^2}-(1+qz)(1+z)^{m-2}\right),\qquad
\mathcal D_k=t^{m-1}(1-1/H)\bigl(t(k-1)-1\bigr).
\]
The nonnegativity of the first magnitude through \(k=m-1\) follows by the recurrence for \(A_m=(1+qz)^m/(1+z)^2-(1+qz)(1+z)^{m-2}\):
\(A_{m+1}=(1+qz)A_m+t z(1+qz)(1+z)^{m-2}\). At each new boundary its coefficient at \(m-1\) is \(m t^{m-1}-q>0\); the other coefficients propagate from \(m=3\). The additional \(z/H\) term is nonnegative in this range by the positive expansion below. Thus only even \(j\) can be negative beyond the first read, and then exactly when \(P_{m,k}/\mathcal D_k>1\). The terminal \(j=1\) and all later reads are positive.

For \(2\le j\le m-2\), the positive expansion with \(1+qz=(1+z)+tz\) gives
\[
[z^{m-j}]\frac{(1+qz)^m}{(1+z)^2}
=(q+1)^m\Pr(Y=j)\;
\mathbf E\!\left[\frac{j(j-1)}{(j+V)(j+V-1)}\right],
\]
where \(Y\sim\mathrm{Bin}(m,1/(q+1))\) and \(V\sim\mathrm{Bin}(m-j,1/q)\). This follows by expressing the coefficient as \(\binom m {m-j}q^{m-j}\) times the expectation (equivalently, reverse the random index in the positive expansion). The expectation is always at most one. For \(j=\lambda+u\sqrt\lambda\) with \(u\) in a fixed compact set, it tends uniformly to \(1/4\), since \(V/\lambda\) tends to one in probability. In the same range the local binomial estimate, from Stirling with mean \(\lambda+o(1)\), gives
\[
\Pr(Y=j)=\frac{e^{-u^2/2}+o(1)}{\sqrt{2\pi\lambda}}.
\]

## The critical window and its count

In this central range, the terms \(z/H\) and \((1+qz)(1+z)^{m-2}\) in \(P_{m,k}\) are negligible relative to the displayed coefficient: the former carries an exponentially small \(1/H\), and the latter loses essentially the factor \(q^k\). The correction satisfies \(\mathcal D_k\sim m t^m\). Because \(m/q^2=o(1)\), the exponential ratio satisfies \(((q+1)/t)^m=\exp(2\lambda+o(1))\). Therefore uniformly on compact \(u\)-sets,
\[
\frac{P_{m,k}}{\mathcal D_k}
=\frac{e^{2\lambda}}{4m\sqrt{2\pi\lambda}}\bigl(e^{-u^2/2}+o(1)\bigr)
=\exp\!\bigl(2(C-C_*)-u^2/2\bigr)+o(1).
\]
This is the source of both logarithms and the constant \(C_*\).

No remote negative layer is missed. When \(k\ge m/2\), the correction is at least \((1/2+o(1))m t^m\). Outside any fixed \(K\sqrt\lambda\) neighborhood of the binomial center, unimodality bounds every atom by the larger of the two boundary atoms, which is \((e^{-K^2/2}+o(1))/\sqrt{2\pi\lambda}\). The expectation can be bounded by one there, and the extra \(z/H\) term adds a negligible contribution uniformly. Taking \(K\) sufficiently large forces the ratio below one. When \(2\le k<m/2\), use \(P_{m,k}\le 2^m(q^{m/2}+q^{m/2}/H)\) from the positive expansion with its ratio bounded by one, and \(\mathcal D_k\gg t^m\). The ratio tends to zero. The first exceptional read is negative by the exact low-precision formula of the fixed-field calculation, which is valid for every \(q>2,m\ge3\).

If \(C<C_*\), no negative layer can occur after that exceptional read. If \(C>C_*\), the negative layers are the even \(j\) in the interval \(|u|<2\sqrt{C-C_*}\), up to \(o(\sqrt\lambda)\) possible boundary deviations. Every one has positive neighboring field-sized reads, so contributes two strict reversals. The interval contains \(4\sqrt{(C-C_*)\lambda}+o(\sqrt\lambda)\) integer positions, half even, giving the claimed count. At equality only an \(o(\sqrt\lambda)\) band can contribute. Beyond the terminal layer the two total orbit counts coincide and the positive comparison stays constant; between field-sized layers the integral Smith log-image function is linear, so interpolating introduces no additional sign change.

Exact orbit-polynomial examples: at \(q=101,m=450\) the estimated \(C\) is \(0.948\), and there are no additional reversals. At \(q=101,m=600\), \(C\approx2.278\) and there are ten additional reversals, from the five negative field-sized reads \(a=589,591,593,595,597\). These illustrate the threshold but are not used in the proof. The [marked matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) and [fixed-field Smith comparison](https://github.com/eliottcassidy2000/math/blob/33792c5c47bfca2ea58bad9ce011a29cafde379d/research/grassmann_common_image_norm_prime_power_reversal_20261214.md) separate the choice of chart and its Smith layers; the new scaling comes from comparing the largest binomial *atoms*, not just a total histogram.
