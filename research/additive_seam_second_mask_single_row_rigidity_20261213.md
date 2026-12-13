# The second additive-seam masks are exactly single-row defects

[The all-rank gap theorem](https://github.com/eliottcassidy2000/math/blob/6966bb0372208cef3291c9da204542fc7a703689/research/hardy_additive_seam_all_ranks_after_gap_seed_20261213.md) gives the minimum $M_0(q)=8\binom{q/8}{2}$ for $q=2^s,\ s\ge6$, and the next attained cost $M_0(q)+3q/8$ for $s\ge15$. It gives an example attaining the second cost; the equality analysis here classifies **every** mask at that cost.

**Theorem.** Suppose $s\ge6$ and a board with $M_0(q)+3q/8$ errors has an optimal affine half. Its error mask is obtained from a unique optimal mask by changing one row covector by a functional nonzero on the common fiber direction. This characterizes the unrestricted second-best masks for every $s\ge15$: the gap seed forces an optimal half at $s=15$, and the all-rank induction does so thereafter. On named rows their number is
$
{s\brack3}_2\,q(q-8).
$
For $s=6,\dots,14$ the theorem concerns only masks at the specified cost that have an optimal half, not the unrestricted second cost at those ranks.

## Exhaust the last cross-cost equality

Use the [optimal-half normalization and sharp gap](https://github.com/eliottcassidy2000/math/blob/5a59a742298bdc03ce7888d834a73fc1b2881ead/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md). Each half has $8r$ rows and eight phases of size $r=q/16$. With one half $H$ fixed and optimal, the cross-error word of an opposite row in phase $a$ is $b+\delta_a+g_x$, where $\delta_a$ is the indicator of the phase fiber, $b$ is a common word on $H$, and $g_x$ is affine on $H$. Write $d_a=\operatorname{dist}(b+\delta_a,\mathrm{RM}(1,H))$. Then $d_a+d_{a'}\ge2r$ for distinct phases, all distances have the same parity, and the target cost requires
$
\sum_a d_a\le 8r+6.
$

**Even distances.** A minimum below $r$ would force the sum to be at least $8r+12$; otherwise at least five phases have distance exactly $r$. The disjoint-residual argument from the gap theorem makes $b$ phase-only modulo a common affine offset as soon as three phases are at distance $r$. The eight-site affine code then forces all phases to distance $r$, with unique minimizers whose residuals match phases by a single translation. Taking all rows minimizing gives an optimal full baseline. A nonminimizing row incurs at least $2r$ extra cross-errors, so there are at most three. Relative to the baseline, $t$ changed rows cost at least $6rt-2\binom t2$ in extra total errors, by single-row toggles and double-counting only shared comparisons. For $t=2,3$ this exceeds $6r$. Thus exactly one row differs and to attain $6r$ it must toggle $r$ bad edges, which is precisely nonvanishing of the change on the fiber direction.

**Odd distances.** The only distribution with sum at most $8r+6$ consists of a single phase $a_0$ at distance $r-1$ and seven at $r+1$: all at least $r+1$ costs $8r+8$, and a minimum below $r-1$ forces a larger sum. The whole cross budget is now used by the minimal distances, so each row is minimizing. For each phase $a$, the minimizing affine function $g_a$ is unique: two different ones are separated by at least $4r>2(r+1)$.

Let $E_a$ be the residual support. For $a\ne a_0$, the triangle bound forces $E_a$ disjoint from $E_{a_0}$ and their union has size $2r$. Equality in the two-fiber bound makes $g_a+g_{a_0}$ phase-only (a nonzero affine difference of weight $4r$ has to contain both full original fibers). Thus $E_a\cup E_{a_0}$ consists of two phase fibers. The XOR of these two phase labels must be $a+a_0$: on eight phases their indicator differs from $\delta_a+\delta_{a_0}$ by an affine word. The parity and XOR of the supported labels vanish on all affine words on three bits.

All seven XORs are different, so the seven two-fiber unions cannot contain two whole common labels. Their common support contains $E_{a_0}$, which must therefore be concentrated in one phase $c$. It fills that fiber except for a single row $y$. For each $a\ne a_0$, the residual is the row $y$ plus the whole fiber $c+a+a_0$. Flipping the transverse coordinate at the single row $y$ changes $b$ to $b+\mathbf 1_y$ without affecting the internal edges of $H$. All residuals are now whole fibers matched by one phase translation. With the unchanged minimizing affine functions on the opposite half this is the optimal baseline; the original board differs only at $y$, as asserted.

## Count the distinct masks

Each codimension-three subspace $K$ gives one optimal mask with all bad pairs inside its cosets. There are ${s\brack3}_2$ choices. For each, choose one of $q$ changed rows and one of $q-8$ covectors nonzero on $K$ (its annihilator has eight elements). All such masks have an untouched affine half not containing the changed row.

None is counted twice. A fixed row change toggles exactly $q/2$ edges, all incident to that row. Two different rows can share at most one changed edge, and for a fixed row the set of changes determines the covector difference. Finally distinct optimal masks from subspaces $K,K'$ have edge symmetric difference $q(|K|-|K\cap K'|)\ge q^2/16>q$ for $q\ge64$. Two single-row-edit radius-$q/2$ sets around different optimal masks therefore cannot meet.

For example the optimal-half class at 64 rows has 4,999,680 such 248-error masks. At 32,768 rows the unrestricted second cost is 67,104,768, with 224,771,669,661,697,966,080 named masks. These are mask counts, not counts of covector lifts or of isomorphism classes.
