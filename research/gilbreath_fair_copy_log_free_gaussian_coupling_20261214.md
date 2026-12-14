# Log-free Gaussian coupling for the optimized fair-copy chain

The [uniform reset](https://github.com/eliottcassidy2000/abstract-structures/blob/cbbd427057b6553ceec0ba8eaac4dedb8ad24300/cards/marked-ray-escape/gilbreath-fair-copy-uniform-regeneration.md) improved the fair-copy rate by truncating the past and approximating all the retained columns at once. A different coupling removes that truncation and every logarithmic loss. It uses the true joint distribution of the next field and edge, conditioned on the current physical column, not independent matching of their separate marginals.

For fixed sign and gap prices \(a,b>0\), let \(E_m(a,b)\) be the optimized joint excess per column in the iid fair \(m\)-copy control, and \(E_\infty(a,b)\) its normalized Gaussian limit from the [original optimized theorem](https://github.com/eliottcassidy2000/math/commit/0e896aab0af742a1397ee9e3d2b6534a52196419). Then for even \(m\),
\[
             \left| E_m(a,b)/\sqrt m-E_\infty(a,b)\right|
                \ll_{a,b}m^{-1/2}.
\]
More strongly there is an online coupling of the normalized messages with the independent-innovation Gaussian chain such that the expected absolute message error is \(O_{a,b}(m^{-1/2})\) at **every** time, with free initialization or the coupled stationary law. A block of \(d\) coupled messages has expected total absolute error \(O_{a,b}(d/\sqrt m)\). This is not a prime-sign distribution theorem.

## 1. Match both innovations using the current column

Condition on the entire last physical column, whose sign sum is \(S_i\). Split the next column into the slots where the current bits are \(+1\) and the slots where they are \(-1\), of sizes \(n_\pm=(m\pm S_i)/2\). The two sums \(U_+,U_-\) of the next signs in those slots are conditionally independent Rademacher sums. The next field and incoming edge are exactly
\[
 H_{i+1}=(U_++U_-)/\sqrt m,\qquad J_i=(U_+-U_-)/\sqrt m.
\]
Couple each \(U_\pm/\sqrt m\) to \(\sqrt{n_\pm/m}Z_\pm\), with conditional expected absolute error \(O(m^{-1/2})\), where \(Z_+,Z_-\) are independent standard normals even conditionally on the past. This follows from the one-dimensional Lipschitz CLT, for example [Raič, equation (3.5)](https://arxiv.org/pdf/1812.08268#page=9), applied before multiplying by \(\sqrt{n_\pm/m}\); zero-size groups have zero error. One may realize both via independent quantile couplings and then sample uniformly within each group conditional on its sum. This keeps the correct full physical column sequence.

Set \(G_{i+1}=(Z_++Z_-)/\sqrt2\) and \(W_i=(Z_+-Z_-)/\sqrt2\). This pair is independent standard normal, independent of the entire past. Since
\[
|\sqrt r-1/\sqrt2|\le\sqrt2|r-1/2|\quad (0\le r\le1),
\]
the conditional joint error is
\[
\mathbb E\!\left[ |H_{i+1}-G_{i+1}|+|J_i-W_i|\,\middle|\,\text{past}\right]
 \ll\frac{1+|S_i|/\sqrt m}{\sqrt m}.
\]
After averaging, the error is \(O(m^{-1/2})\) because \(\mathbb E S_i^2=m\). No small-denominator issue occurs even for a unanimous current column. The rotated Gaussian pair has no residual conditional covariance.

## 2. Charge a one-step error only while a future Gaussian reset can still see it

The message map at fixed field \(h\) and coupling \(j\) is
\[
T_{h,j}(d)=ah+\operatorname{sgn}(j)\operatorname{clip}(d,-b|j|,b|j|).
\]
It is 1-Lipschitz in \(d\), and at fixed \(d\) it is Lipschitz in \((h,j)\) with constants \(a,b\). For the latter, rewrite its second term as \(\operatorname{sgn}(d)\operatorname{clip}(bj,-|d|,|d|)\).

Compare two complete trajectories by replacing one physical map at a time. The hybrids use physical maps before the changed time and only Gaussian maps after it. For the replacement at time \(i\), the two incoming messages coincide, so the immediate error is bounded by
\[
 a|H_{i+1}-G_{i+1}|+b|J_i-W_i|.
\]
All future Gaussian pairs are independent of that error. In two consecutive *Gaussian* maps the event
\[
 |W_j|\le1,\quad aG_{j+1}>2b,\quad |W_{j+1}|\le1
\]
erases any difference in starting messages; the first update puts both messages above \(b\), and the second clips both to the same endpoint. It has a fixed positive probability depending only on \(a,b\). Disjoint pairs of maps give independent reset tests. Before the first reset, each map is nonexpanding. Therefore the expected contribution of the replacement at \(i\) to the final error \(r\) maps later is at most \(O_{a,b}(m^{-1/2})\rho^r\) for some \(\rho<1\). Sum this geometric bound over the hybrids. Free initialization \(aH_0\) can be coupled to \(aG_0\) by the scalar CLT and adds only the same order; the stationary assertion follows by taking the common-past limits (or weakly limiting these uniform couplings). This proof only uses Gaussian resets downstream; no conditioning on future resets of the physical path is needed.

Finally, the center increment of the two boundary-spin optima equals \(\max(|D_i|,b|J_i|)\); this is Lipschitz with constants \(1,b\). Its expectations differ by \(O_{a,b}(m^{-1/2})\) at all times. The separately minimized floors are absolute first moments, also covered by the scalar bound. Averaging proves the claimed rate for the optimized cost.

## Archive routes

- [Precision reset boards](../05-knowledge/results/reset_20260926_board.md): charge a local numerical error only until a witnessed reset makes its previous address irrelevant.
- [Phase-cell owners and controlled forgetting](../07-reflections/lrc14-the-missing-state-is-heavy-phase-cells-and-owner-switch-skeletons-codex-S10.md): keep the actual previous-column owner to choose the joint law; do not match the projected variables as if their frames were already aligned.
- [Signed cube packets and integer-clock gates](../05-knowledge/results/cube_unitary_clock_packets_20261018n.md): split along a named binary sign before comparing matrix-valued or scalar outputs.
