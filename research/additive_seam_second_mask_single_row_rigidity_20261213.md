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


## The complete affine-half cost spectrum

A second-minimizing mask has exactly **$q-7$ optimal affine halves**, compared with $2(q-8)$ for an optimal full mask. Let $K$ be the baseline fiber direction, $x$ the changed row, $\delta$ the row's covector change, and $A=M_0(q/2)$. The multiset on all $2q-2$ affine halves is
$
\begin{array}{c|r}
\text{cost}&\text{multiplicity}\\ \hline
A&q-7\\
A+3q/16&q-16\\
A+q/4&7\\
A+q^2/64&7\\
A+q^2/64+q/8&7.
\end{array}
$

For each nonzero normal $a$, distinguish the two parallel halves by whether they contain $x$. If $a|_K\ne0$, both pullback halves have eight fibers of size $q/16$ and initial cost $A$. The one excluding $x$ stays optimal. The one containing $x$ also stays optimal if $a=\delta$, since no difference inside it sees $\delta$. For the seven other normals with $a|_K=\delta|_K$, the new row toggles $q/4$ edges in that half and none was bad: $\delta$ vanishes on $K\cap\ker a$. For the $q-16$ normals with $a|_K$ neither zero nor $\delta|_K$, that restriction is nonzero, so $q/32$ toggled edges were bad, giving increase $q/4-2(q/32)=3q/16$. The seven nonzero normals annihilating $K$ give four undivided fibers on each half, raising the baseline to $A+q^2/64$. On the side containing $x$ the edit toggles $q/16$ bad edges and $q/4$ edges in all, giving a further $q/8$.

In particular $q-8$ of the optimal halves exclude the defect row, and precisely one contains it. The normal of that exceptional half is the row change itself. Direct pair counting at 64, 128 and 256 rows agrees with all five multiplicities.


## Whole cost distribution on affine k-flats

The same calculation gives every cost, not just the optimal-flat count, at every lower dimension. Write the ambient dimension as $s$, the baseline fiber direction dimension as $d=s-3$, and the change as $\delta$ at row $x$, with $\delta|_K\ne0$. For a $k$-flat direction $D$, put $t=\dim(D/(D\cap K))$ and $j=k-t$. The unedited cost is $b_t=2^t\binom{2^j}{2}$. Use binary Gaussian coefficients, with impossible parameter choices counted as zero. Define
$
A_t={d\brack j}_2{3\brack t}_2\,2^{t(d-j)},\quad
B_t={d-1\brack j}_2{3\brack t}_2\,2^{t(d-j)},\quad
C_t={d-1\brack j}_2{3\brack t}_2\,2^{t(d-1-j)}.
$
Here $A_t$ counts all such $D$, $B_t$ those with $D\cap K\subseteq\ker\delta$, and $C_t$ those with $D\subseteq\ker\delta$. Indeed choose the intersection in $K$ and the image in the three-bit quotient; each lift is the graph of a linear map into the quotient of $K$ by that intersection. Inside $\ker\delta$ the kernel dimension drops by one but the image still ranges over the full three-bit quotient.

For each $t$, the three contributions to the full cost histogram are
$
\begin{array}{c|r}
\text{cost}&\text{multiplicity}\\ \hline
b_t&(2^{s-k}-1)A_t+C_t\\
b_t+2^{k-1}&B_t-C_t\\
b_t+2^{k-1}-2^{k-t}&A_t-B_t.
\end{array}
$
Sum contributions when displayed costs coincide. All translates but one avoid $x$. In the translate through $x$ there is no change if $\delta|_D=0$; otherwise $2^{k-1}$ edges toggle. The number of previously bad edges toggled is zero if $\delta|_{D\cap K}=0$, and $2^{j-1}$ otherwise. Terms with impossible restrictions contribute no flats. In particular the last row can be a decrease when $t=0$, or yield an unchanged count when $t=1$. The formula includes the affine-half spectrum above and refines the [optimal-flat count](https://github.com/eliottcassidy2000/math/blob/1a0e0d230fa0d5e261ebe962f34718443ee2dbdc/research/cauchy_additive_seam_second_cost_optimal_flat_profile_20261213.md).
