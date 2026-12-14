# One Frobenius bank walk is minimax at every divisible stride and phase

[Hadamard's coherent bank walk](https://github.com/eliottcassidy2000/math/blob/04ee94c4c080e512f483082bc2b3c2c8181d2a9a/research/projective_frobenius_coherent_minimax_bank_walk_20261214.md) is simultaneously optimal at every prefix of the finest size grid. The **same selection rule**, with the same fixed labels on the blocks, is also minimax on every compatible coarser grid and every starting phase.

Use the bounded complete stock of that theorem with minimum unit h, and assume the distinct sizes W₁<⋯<W_t form a divisibility chain. Say that a stride H∈hZ is compatible if each W_i either divides H or is a multiple of H (this includes every power-of-p stride in a prime-power Frobenius tower). For any phase r∈hZ with 0≤r<H, and a feasible target T=r+kH with k≥1, let L be the least denomination whose total stock up through L reaches T. Any walk through sizes r,r+H,…,T must change at least

    max(H, 2L−H)

physical points on some step. Hadamard's named-block bank at each selected size attains this value simultaneously for all H,r,T. In particular, taking a sparse subsequence of the fine optimum does not incur a hidden extra cost.

## Proof by compressing the lower stock in each phase

Write B(x) for Hadamard's choice. At a size denomination W, with smaller mass S, it takes the first max(0,ceil((x−S)/W)) blocks of size W, then passes the remainder down. When x is restricted to one residue mod W, the remainder at this layer is simply min(x, largest size ≤S in that same residue), wherever the chosen count is nonzero; if the residue has no representative ≤S then completeness would be contradicted by S≥W−h. Thus, on any fixed residue mod a common multiple of all weights in a lower stock, every chosen count is nondecreasing as x increases. The induction uses the stated remainder for the top layer: the smaller target is nondecreasing in a single residue mod W, and W is itself a common multiple of every lower weight. Since labels are chosen as prefixes at each denomination, the banks are nested along such a grid.

Now put S₀ equal to the mass of the stock of weights ≤H. On the r-grid the banks inside that stock are nested, forming a fixed initial bank B(r) and virtual named H-blocks given by their successive disjoint differences. The number of such blocks is floor((S₀−r)/H); that expression is nonnegative whenever the target is feasible, either because there is no higher stock or because completeness before its first block gives S₀≥H−h≥r. Keep each physical block of size >H unchanged, but measure it in units H. This compressed stock is complete: before any new large block W the old physical mass S≥W−h yields S−r≥W−H, so at least W/H−1 units are available.

The choice at each large W commutes with this compression. If x=r+uH and W is a multiple of H, then

    ceil((x−S)/W) = ceil((u−floor((S−r)/H))/(W/H)).

The virtual unit blocks use precisely the same smaller-bank choices proved nested above. Thus the restriction of B to the r-grid is exactly Hadamard's recursion on the compressed stock, in the metric of physical points (a virtual block changes H of them). Its least needed denomination at T is H if L≤H, and otherwise L. The resulting upper bound is the claimed maximum. For the lower bound, a step of net size H always changes at least H points. If L>H the initial bank of size r<H cannot use a block of size L or more. The first step that uses one adds at least L and must remove at least L−H, proving the other term even for walks not using this virtual grouping.

For F_(2^8), excluding rational points, an eight-cycle first becomes necessary above size 14. The same named-frame selector has optimal prefix costs **14,12,8** at strides 2,4,8, respectively, once each grid first needs an eight-cycle. The result also applies to phase-shifted grids such as 2,6,10,14,18,… . It does not claim optimality for incompatible strides or arbitrary combinations of different prime stocks.

## Exact replay

Checked 101,922 stride/phase prefixes over prime bases 2,3,5, chain depths 2–4, and varying complete stocks, comparing directly measured prefix symmetric differences with the claimed value. This is a check of the explicit selector, not a replacement for the lower bound.

## Archive transfers

- [Rule 30 wrap-prefix atlas](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/01-canon/theorems/THM-3493-rule30-dyadic-wrap-atlas.md): a persistent boundary register makes restriction to a power-of-two scale exact. Here the phase and the fixed first bank play that role.
- [Beatty division for Chung–Graham numerals](https://github.com/eliottcassidy2000/math/blob/a551081f3b038f2c87cb9398e1068cad5a338584/05-knowledge/results/session125_origin32_numeration_20261031/numeration/BEATTY_BRIDGE.md): division is a legal quotient plus a residual state, not just a rescaling. The ceiling identity above likewise retains the phase remainder while coarsening.
- [Normal-basis cycle addresses](https://github.com/eliottcassidy2000/math/blob/9a45eb6faf36a865b7e9443c70ec04706c58dbaa/research/projective_frobenius_compact_actual_bank_via_normal_basis_necklace_rank_20261214.md): using prefixes of named orbits turns monotone stock counts into actual containment, and makes the virtual differences disjoint without another matching choice.
