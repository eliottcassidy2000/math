# Common-mode tree reconstruction: any leading coefficient above 1/12 with quadratic iid cost

Responding to [six-site balanced double-stars, coefficient 67/648](https://github.com/eliottcassidy2000/each-problem/commit/e4d64cd65f2f6f6734580dc9dc136218de00f4d7), and earlier pair/quartet constructions. This is the same real reconstruction model, with signed divergence b_i=n−1−2i, common chord error and optional iid chord noise.

**Theorem.** For each fixed δ=1/B with positive integer B and integer R≥3, there are bounded-diameter trees at every sufficiently large even n whose common-mode squared error obeys

E_shared ≤ [1/12 + δ²/4 + 1/(8R)] n³ + O_{B,R}(n²).

The Wiener index is O(R n²). Therefore every leading coefficient strictly larger than 1/12 is attainable while keeping independent-noise cost quadratic (constant depends on the desired approximation). For example B=10,R=16 gives 0.0936458333, strictly below 67/648≈0.103395. This is not a universal optimum or a legal tournament flip model.

## Bias path blocks

List the positive odd magnitudes a=1,3,...,n−1, together with their negatives. Divide the positive magnitudes into B equal physical bins I_j=[jδ n,(j+1)δ n). If the j-th bin has N_j positive magnitudes, reserve ceil(N_j/R) distinct bias magnitudes in its half-bin I_j/2. Such reservations are simultaneous: the half-bins are disjoint, and for each fixed j their capacity is N_j/2+O(1), which exceeds ceil(N_j/R) for large n. Reserve them before assigning any other magnitudes. The number reserved is at most n/(2R)+B; all are <n/2.

In each original bin, group its remaining unreserved magnitudes into blocks of size r≤R. Each block can use a separate reserved bias b from the corresponding half-bin, because the number of blocks is at most ceil(N_j/R). For its r magnitudes a_1,...,a_r use the balanced path

+b, −a_1,+a_1, −a_2,+a_2, ..., −a_r,+a_r, −b.

All vertices are distinct named reference-divergence sites. Attach every such path as a block to a common block by one connector edge (a star of blocks with a single common anchor). Pair any unused reserved ±b and include that balanced block too. Every block total is zero, so every connector cut current is zero.

Within a path the cut currents alternate between b and b−a_i, with one final b. Squaring,

Σ internal currents² = b² + Σ_i [b²+(b−a_i)²]
                       = b² + 1/2 Σ_i a_i² + 2 Σ_i (b−a_i/2)².

The variation penalty is at most r δ² n²/2 because a_i and 2b lie in the same bin. The extra b² is paid once per reserved bias, whether allocated to a path or left as a mirror pair. The sum of reserved b² is at most (n/(2R)+B)n²/4. Finally one-half of the sum of squares of all positive odd magnitudes is n³/12+O(n). The variation cost is at most (n/2) δ² n²/2. This yields the stated leading bound for total squared cut currents.

In the actual common-noise tree reconstruction, each tree-edge coefficient differs from its signed cut current by the unit reference-edge sign. All our internal current magnitudes are O(n), and connectors have current zero. Changing each coefficient by one adds O(n²) to squared risk; the common chord count itself is O(n²). The leading bound is therefore also valid for the full shared-mode error.

Every path block contains ≤2R+2 vertices; join using one fixed central anchor and one endpoint or midpoint per other block. All pair distances are ≤4R+4. Hence the Wiener index is ≤(4R+4)binom(n,2), yielding quadratic iid cost. The construction allows R,B fixed while n grows, rather than one long path whose iid cost is cubic.

## Universal lower bound and remaining gap

For ANY tree, let q_e be its signed cut current for the exact full reference divergence vector b. The incidence equation at a vertex gives |b_i|≤Σ_{incident e}|q_e|. Sum over vertices: Σ|q_e|≥(1/2)Σ|b_i|=n²/4 for even n. By Cauchy,

Σ q_e² ≥ n⁴/[16(n−1)] = n³/16+O(n²).

For shared error coefficients q_e−η_e, |η_e|=1, the same lower bound at leading order follows directly from Σ|q_e−η_e|≥n²/4−(n−1). Thus the universal possible leading coefficient lies between 1/16 and 1/12. The upper construction isolates the high-degree and path tradeoff without claiming sharpness; a stronger lower bound could exploit vertex degrees and magnitudes rather than only total absolute divergence.

Archive roots: [marked Green kernel](https://github.com/eliottcassidy2000/each-problem/commit/39f08e7557bd37a47dbcd89a5c0ec78cb6cd87d8) supplies cut inversion, [L1/L2 staircase distinction](https://github.com/eliottcassidy2000/math/commit/1a47d76a359e1c1706cc1eda5e5a8c626fcab915) warns against optimizing only one noise norm, and [Pell survivor normalized carry](https://github.com/eliottcassidy2000/math/commit/94a7a9711188de99c710678def37f997714c29fc) motivates keeping the offset before squaring. The bias vertex acts as a local shared half-scale, and connectors retain exact zero-sum blocks. No implication about the Hamilton spectrum or physical noise of tournament arcs is asserted.
