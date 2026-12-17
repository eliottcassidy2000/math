# Interior profile mass lowers the uniform Artin bound to 70Δ

The [420Δ two-sided microcell bound](https://github.com/eliottcassidy2000/math/blob/435b93dff714c32730539f9e637ec37e8adfbf64/research/hardy-artin-uniform-bin-422-delta-two-sided-microcell-integral.md) still uses a coarse **lower** bound on bin profile mass. The pinned source supplies a stronger pointwise statement on the bin interior. Keeping it and charging the same β buffer in the microcell sums yields **70Δ** under the original hypotheses. The grid, original unnormalized profile, and common-normalizer architecture are unchanged.

## Restoring the interior plateau

Write h=Δ and b=β/h≤1/4, and let S₀ be the profile bound called `w901869` in [M08832.w989240](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M08832.lean#L17-L31). The lemma bounds the bin profile below by `(1−β)S₀` throughout `[x+β,x+h−β−η]`. Outside this smaller interval it is nonnegative. Thus its actual integral `I` obeys
`I ≥ (1−β)(h−2β−η)S₀ ≥ (1−β)(1−3b)h S₀`,
using η≤β. Compared with the source's hS₀/8 bound, this multiplies the upper bound on `(W/I)n c1` by
`t=1/[8(1−β)(1−3b)]`.
This is the only change needed to [M35510's cc·n estimate](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M35510.lean#L83-L112). It scales both the probability-mass and local tolerance estimates.

## Keep the buffer on both sides of the microcell sum

All eligible microcells lie within a length `D=h−β`. For increasing exponential use its left-sample integral bound on this interval. For decreasing exponential use the exact integral on each microcell, with prefactor `(η/2)/(1−exp(−η/2)) ≤ exp(η/2)`. Define `E_+(z)=(exp(z)−1)/z`, `E_−(z)=(1−exp(−z))/z`, with z=D/2. Then:

- The uniform common mass bound is `q=(2/5)t(1−b) E_+(z)`.
- The local coefficient 640 is multiplied by `r=t(1−b) exp(η/2) E_−(z)).

The same q applies to every cell and group member. Scaling every weight up by 1/q and dividing the assembled inequality by the new normalization squared, as in the source crosswalk, multiplies that local coefficient by q. In particular the improvement in the proved plateau is used twice in **q r**, not cancelled: the local cost shrinks as well as the normalized probability budget.

For the numerical bound,
`t(1−b)≤(1/[8(1−1/16)])·[(1−b)/(1−3b)] ≤ 2/5`.
Also η≤1/16 and D≤1/4, so exp(η/2)<32/31 and `E_+(z)E_−(z)=[sinh(z/2)/(z/2)]²<401/400` by the earlier positive-series estimate. Therefore
`qr < (2/5)³(32/31)(401/400)`,
and `q ≤ (2/5)² exp(1/8) < (4/25)(8/7)`.

## Assemble on the original grid

Use the [summed-envelope factor 819/500](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bc9c330a8b3f4aa1e7898a5991757939aad7dc5c/research/artin-uniform-bin-447-delta-trapezoid-kernel.md) and the exact remainder scaling. The `|G|/c1²` coefficient is less than `640·(819/500)·(2/5)³·(32/31)·(401/400)<70`. The stand-alone `1/c1²` coefficient `(25/4)q²` and `|G|/c1` coefficient `320q` are each below 70 as well. Hence the common `ΔH(|G|+1)(1/c1²+1/c1)` form has constant 70. No new estimate of cell-specific masses is assumed; all the added leverage comes from the source's already proved interior plateau.

This is a paper derivation from the pinned arithmetic-grid hypotheses, not a Lean-kernel replay, a nonuniform mesh argument, or a proof of an absolute-shtuka claim.
