# Exactly k available sizes suffice: a one-sided moment shares the forcing digit

The [one-register-per-color clique reduction](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) and the [isolated balance reservoir](https://github.com/eliottcassidy2000/each-problem/blob/5c73eb44c02545dcaafc85685864b9a8fa790c53/erdos-600/exact-score-alphabet-isolated-balance-reservoir.md) reduce to k+2 physical sizes. For k≥3 the parsimonious reduction can use **at most k sizes**. The top second-moment inequality and helper forcing share a digit because both residuals have the same one-sided sign. The lowest equation needs only size-one pages. For fixed bundle size h, the same idea gives d=ceil(k/h) available sizes whenever d≥3, with output length F_h(k)N^O(h). This is a palette-size improvement within compact star forests, not a claim of a uniform fixed-degree reduction after bundling an unbounded number of colors.

## Make one logical row an extremal bound

As in the parent reduction use signed x_j∈{−1,0,1}, deficits u_j=1−x_j≥0, and one choice/three edge moment equations for each color. Keep the separate ternary color-pair equation enforcing one selected edge per pair once all endpoint constraints are established.

For the last color reserve its second moment as the **sole highest row**. Group the other k−1 colors into their usual bundles, place the ternary pair check in the *lowest* bundle, and put the last color's other three checks (vertex choice, incident edge count, first endpoint moment) in a strictly **intermediate** bundle. Such a bundle exists for k≥3. This gives d=k logical rows L_i(x)=T_i for i=0,...,d−1, where L_i has nonnegative integer coefficients a_ij. Bounded-size bundles are combined using the carry-free signed radix of the cited one-color construction; constants remain F(k)N^O(1). For h-color bundles, move the other checks in the top bundle to an intermediate bundle instead; its length remains O(h).

Under the intermediate row alone, the last color has one chosen vertex of label a, total incident edge deficit k−1, and first moment (k−1)a. Hence its second-moment deficit sum is at least (k−1)a², since Σ_e u_e (id(endpoint_e)−a)²≥0. In the nonnegative-coefficient representation, the chosen vertex contributes (k−1)(N²−a²) to that same deficit row, so the row's total deficit is at least the required (k−1)N². Upon converting from deficits to signs, this becomes

    L_(d−1)(x) ≤ T_(d−1).

This upper bound does not use the lowest row or the pair check. Equality is precisely the remaining endpoint-variance condition.

## Use the same size at candidates and at the highest helpers

Choose a new radix B large enough to exceed all signed digit discrepancy bounds below, and B≥2. The available physical sizes are

    1,      λ_i=2B^i−1  (1≤i≤d−1).

Every candidate center has the *existing* size λ_(d−1). For every i≥1 and candidate j, attach a_ij distinct size-λ_i helpers by one eligible edge per helper; complete each edge with its own size-one light page. Encode a_0j instead by attaching a_0j private triangles with both new vertices of size one. This adds 2a_0j to the candidate’s degree but introduces no helper moves or eligible edges. The eligible graph consists of stars and isolated sites; the base is cap one.

Let H be the number of ordinary helpers and y_e their signs. Add H+Q isolated eligible sites of the existing center size, where Q is the candidate sign total forced by any clique solution. Reject trivial inputs incapable of having enough candidates in the first place, so Q is nonnegative. These isolates contribute no score.

Factoring the degree and page contributions gives the exact gain

    2Σ_i B^i L_i(x) + 2 B^(d−1) Σ_e y_e + Σ_e x_(parent(e)) y_e.

The helpers have weighted degree λ_(d−1)+1=2B^(d−1), which is the **same highest digit** as the last moment row. Prescribe target

    2Σ_i B^i T_i + 2 B^(d−1) H + Σ_(i≥1) T_i.

Choose B strictly larger than every possible residual in each lower position, including the lowest mixed term 2(L_0−T_0)+Σ_e x_parent y_e−Σ_(i≥1)T_i. Such a B is bounded by a fixed multiple of one plus H, the sum of all row coefficients, and the absolute targets; its binary length is polynomial. Reduction modulo B and successive division force the mixed lowest residual to zero and each intermediate L_i=T_i. At the top, the sole equation is

    L_(d−1)(x)+Σ_e y_e = T_(d−1)+H.

The intermediate checks have already given L_(d−1)≤T_(d−1), and Σ_e y_e≤H always. Consequently **both bounds are equalities**, forcing every helper to +1 and enforcing the last endpoint check. Now Σ_e x_parent y_e=Σ_(i≥1)L_i(x)=Σ_(i≥1)T_i, so the already-zero lowest residual enforces L_0=T_0. The clique pair check can now be interpreted without carries, since all endpoint checks hold. Finally the centers and helpers have known total sign Q+H, and the isolated reservoir of exactly that size must be entirely −1 by balance. This proves a bijection to the cliques and uses only d actual sizes.

There is no legality loss in sharing the top size: all moved fibers originally have size at least two, so a unit change never empties one; each lifted edge reads its unique old page fiber. The theorem concerns compact exact-score slices, not threshold approximation or the unrestricted Erdős #600 gap.

## Three archive checks

- [Triangle variance controls](https://github.com/eliottcassidy2000/math/blob/ffb97a69efdcef7b9c2e2e7e34eac05f552abed3/05-knowledge/results/session138_stability_and_actual_contexts_20261102/stability/TRIANGLE_VARIANCE.md) keep a nonnegative local expression visible. Here nonnegative variance provides the one-sided inequality needed to share a physical digit.
- [Signed half-fiber Fourier gate](https://github.com/eliottcassidy2000/math/blob/ffb97a69efdcef7b9c2e2e7e34eac05f552abed3/01-canon/theorems/THM-2115-signed-half-fiber-fourier-toeplitz-gate.md) separates a saturated lower-order read from its missing sign test. Here joint saturation is used only after the intermediate moment checks are already established.
- [Two-prime Smith forest splitting](https://github.com/eliottcassidy2000/math/blob/ffb97a69efdcef7b9c2e2e7e34eac05f552abed3/05-knowledge/results/littlewood_two_prime_smith_height_forest_split_algorithm_20261212.md) keeps the charged coordinate explicit when copies split. Our light-page triangles encode the bottom coordinate without creating any additional movable copy or alphabet value.
