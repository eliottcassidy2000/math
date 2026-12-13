# The sharp next gap above an optimal-half seam

If a 64-row seam has an optimal 32-row affine half, its total error is either **224 or at least 248**, and 248 is attained in this class. If a 128-row seam has an optimal 64-row affine half, its total is either **960 or at least 1008**, and 1008 is attained in this class. These are conditional classifications, not an increase of the unrestricted 128-row lower bound. In particular a hypothetical unrestricted 64-row board with 232–246 errors has *no* optimal 32-row half. This sharpens the optimal-half branch of the [existing all-board gap and 128-row bound](https://github.com/eliottcassidy2000/abstract-structures/blob/71748fd472a858d9165e51e3506cf46055ee7b42/matrix-tournament/additive-seam-post-optimum-gap-and-128-floor.md).

## Setup and the narrow cross budget

Use two affine halves $H,H'$ of $8r$ rows each, with $r=4$ or 8. The known rigid optima on $H$ have eight parallel $r$-point fibers, and $H'$ has internal cost at least the same number of errors. Use the [rigid-half normalization](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md). Phases are $a\in\mathbf F_2^3$, represented $r$ times on each side. The cross-error word of a row of $H'$ in phase $a$ is $b+\delta_a+g_x$ on $H$, with a common Boolean word $b$, fiber indicator $\delta_a$, and arbitrary affine word $g_x$.

Let $d_a=\operatorname{dist}(b+\delta_a,\mathrm{RM}(1,H))$. The earlier triangle inequality gives $d_a+d_{a'}\ge2r$ for distinct phases. All $d_a$ have the same parity, since $r$ and the weights of affine functions on $H$ are even. Write $M_0=8\binom{2r}{2}$ for the full pullback cost. If the full cost is less than $M_0+6r$, the cross cost is less than $8r^2+6r$: the two internally optimal budgets already contribute $16\binom r2$. It follows that
$
\sum_a d_a<8r+6 .
$

If the distances were odd, all at least $r+1$ would give sum at least $8r+8$. Otherwise their minimum $p\le r-1$ forces the sum at least $p+7(2r-p)\ge8r+6$. Thus they are all even. Now a minimum below $r$ would similarly cost at least $8r+12$. Hence all $d_a\ge r$, and at least six of them equal $r$.

## Low cross cost forces a phase word

For distinct phases with $d_a=d_{a'}=r$, choose minimizing affine words $g_a,g_{a'}$. The residual supports are disjoint: otherwise their symmetric difference would have weight less than the distance $2r$ of a two-fiber indicator from the affine code. Moreover $g_a+g_{a'}$ is constant on every fiber. Indeed an affine difference of nonzero linear part has weight $4r$ and must contain both full fibers to keep the resulting symmetric difference at weight $2r$. Being constant on one complete fiber forces it to be constant on all parallel fibers. The zero and constant-one cases do not add exceptions (constant-one has weight $8r$ and cannot meet the equality).

Fix one of the minimizing words as a common affine offset. If the resulting $b$ were nonconstant on some fiber, the residuals of any three of the minimizing phases would restrict there to three choices from only two nonempty complementary supports. Two would overlap. Thus after subtracting an affine offset, $b$ is a word on the eight phases.

For a phase word, a non-phase-affine approximation disagrees on exactly half of every fiber; a phase-affine approximation, by contrast, has weight a multiple of $r$. At a phase with $d_a=r$, this gives that the phase word $b+\delta_a$ is at odd Hamming distance one from the affine code on three bits, so $b$ has even weight. Every odd word on eight sites is at distance one from this code: the eight single-bit changes of its 16 affine words are disjoint by minimum distance four and exhaust the 128 odd words. So in fact **all $d_a=r$**, with unique minimizers.

More precisely the $r$-point residual fiber in phase $a$ is $a+t$ for a single common $t\in\mathbf F_2^3$. To see this, the even cosets of the affine code on eight sites are represented by $\delta_a+\delta_{a+t}$ for the eight values of $t$, independently of $a$. Changing $a$ produces either zero or the indicator of a two-plane, an affine word; distinct $t$'s are distinct cosets by taking $a=0$ and using minimum distance four. Choose the $t$ representing $b$. This is also the [exact translation mechanism in the equality join](https://github.com/eliottcassidy2000/math/blob/df579691a2e7b306dc18b9409ca55a99429de0e0/research/heraclitus_additive_seam_64_optimal_masks_rigidity_20261213.md).

## A small deviation is at most two row edits

Replace each $H'$ correction by its phase minimizer. The resulting baseline is a full optimal pullback. In detail, for two phases $a,a'$ the sum of the two residual corrections is the phase word $\delta_a+\delta_{a+t}+\delta_{a'}+\delta_{a'+t}$. Its linear part vanishes on $a+a'$, by invariance under translating by that vector. It therefore does not perturb internal comparisons in $H'$ (the shared affine offset cancels and the transverse constants do not enter). The cross errors join whole matched fibers by the translation, so all bad cliques are parallel affine cliques of $2r$ points, on cosets of a fixed subspace.

A nonminimizing row costs at least $2r$ extra cross-errors: its affine correction differs from the minimizer by a nonzero affine word of weight at least $4r$, and could cancel at most $r$ errors. The assumed cross excess is less than $6r$; there are therefore at most two such rows. On the full optimal baseline, one changed row toggles $8r$ comparisons, at most $r$ previously bad, giving net increase at least $6r$. Two changed rows give increase at least $12r-2$, since only their shared comparison can be toggled twice. Both violate a strictly positive gap less than $6r$. Changing just one row in $H'$ by a covector nonzero on the common fiber direction attains exactly $6r$: it toggles $r$ bad and $7r$ good comparisons and leaves $H$ intact.

Thus the first post-optimum error in the optimal-half branch is $M_0+6r$. The unresolved 944–960 interval at 128 rows lives entirely in the branch without an optimal 64-row half.
