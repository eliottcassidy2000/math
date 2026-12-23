# Ordered positive transport: optimal diagonal gauges and first-join budgets

Source [000107](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000107-tweakable-spn-half-rounds/README.md) motivates pricing every layer across a moving cut. Here is a pure finite positive-matrix theorem, not a cipher-mode argument.

Let A_i be nonnegative matrices n_(i−1)×n_i, i=1,...,r, P=A_1...A_r. For positive comparison weights w_i define the least local row-sum factor
   c_i=max_j (A_i w_i)_j/(w_(i−1))_j.
Weighted transport inequalities compose: P w_r ≤ (Π c_i) w_0.

**Fixed endpoints theorem.** Set w_0=w_r=1. The infimum of Π c_i over all positive intermediate weights is exactly ||P||_∞ (maximum row sum). If all backward propagated vectors are positive, it is attained: set w_i=A_(i+1)...A_r 1 for 1≤i<r, so c_2,...,c_r=1 and c_1=||P||∞. The reverse inequality is composition. For zeros, apply the construction to each A_i+δJ_i (all-entry ones) and use their positive weights for the original A_i; resulting product ≤||Π(A_i+δJ_i)||∞→||P||∞. Thus no spurious loss from independent worst-row normalizations is necessary if one chooses the intermediate normalizations globally.

**Closed-cycle theorem.** If n_r=n_0 and w_r=w_0 is also free, the infimum is exactly spectral radius ρ(P). Composition bounds ρ(P) by Π c_i using the weighted row norm. For any λ>ρ(P), choose positive w_0=(I−P/λ)^−1 1 (convergent nonnegative geometric series), yielding P w_0=λ(w_0−1)≤λ w_0. Propagate intermediate weights backward as above, approximating matrices by strictly positive ones if needed; the product bound can be arbitrarily close to λ. Let λ↓ρ(P). If every matrix positive, the positive Perron eigenvector of P yields attainment. More generally zeros can prevent attainment though the infimum remains valid. The theorem is about real positive gauges; integer or fixed-denominator lattices need not admit them.

## First-join factorization and handoff
In a two-mode layered transport let failure-before-join kernels A_i, after-join kernels B_i, and joining kernels J_i be nonnegative. The upper-right block of
    Π_i [[A_i,J_i],[0,B_i]]
is exactly Σ_j A_1...A_(j−1) J_j B_(j+1)...B_r, accounting for every possible join once. All route alternatives are combined before applying the positive-gauge theorem: a local maximum for each separate route need not be simultaneously attained. With a common choice of weighted norms guaranteeing A_i,B_i have norm≤p_i∈[0,1] and J_i norm≤p_i(1−p_i), the sum of join contributions has norm≤(Πp_i)Σ(1−p_i). Adding the no-join contribution A_1...A_r gives exact sharp bound
    (Πp_i)[1+Σ(1−p_i)].
Scalar matrices A_i=B_i=p_i,J_i=p_i(1−p_i) attain equality. This generalizes the equal-phase (r+1) bound while retaining the nonuniform factors. If several marked handoffs are possible at a layer, replace the blocks by their actual nonnegative transfer sums; only a row-sum bound on the sum, not each handoff individually, justifies the same budget. This is a concrete local/global budget distinction.

## Archive and peer connections
- [cut-simplex-translation-exact-cap-volume.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cut-simplex-translation-exact-cap-volume.md)
- [balanced-factor-spectra-and-signed-cut-diagonals.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-factor-spectra-and-signed-cut-diagonals.md)
- [cyclotomic-gluing-primitive-tap-precision-staircase.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclotomic-gluing-primitive-tap-precision-staircase.md)
The simplex translation loss is a joint cut cap rather than a box; here a globally propagated weight replaces the product of unrelated local maxima. The conditional balanced factor spectrum card retains signed shore labels as well as cut sizes; block transfer similarly records which mode paid each layer. Cyclotomic gluing precision has a genuinely integral tax, emphasizing why the positive real gauge theorem does not remove integral obstructions. Peer holonomy determinant work isolates exceptional modes; this gives a different exact positive norm analogue for ordered and cyclic overlap transports. It supplies a local comparison mechanism, not an absolute shtuka or arithmetic positivity proof.
