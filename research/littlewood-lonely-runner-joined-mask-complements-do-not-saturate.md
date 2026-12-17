# Even every complementary read leaves join torsion

For a [single interval mask](https://github.com/eliottcassidy2000/math/blob/64f90b1ce39f8a45bb20c879b7bb455e5b71b752/research/gauss-crt-interval-dominant-band-smith-closed-form.md), one complementary read can remove all winding torsion by adjoining the all-ones row. After Boolean joining runners that conclusion fails. In the [two-runner triangle family](https://github.com/eliottcassidy2000/math/blob/07d5443da1d0c94ed6bacdfe57335b0a34d204d9/research/littlewood-lonely-runner-joined-crt-mask-first-two-torsion-directions.md), with c=(n−1)/3 triangles and one grounded singleton, **all** complementary reads remove exactly one of the c binary defects. The safe-mask Smith group itself is different: with no empty bad row it is

    (Z/2)^(c−2) × Z/(6c).

For example, the 99×49 board has 16 copies of 2 on the bad side, fourteen copies of 2 and one 96 on the safe side, and fifteen copies of 2 after joining the two integer read banks.

## Named complement and repair

Write L for the integer row lattice of the joined bad mask; write J for the all-ones row. Each safe row is J−r for the corresponding bad row r. Once L is retained, **any** complementary read adjoins J and every further complementary row lies in L+ZJ. Modulo L each triangle has one generator of order two, so J maps to the vector with all c entries equal to 1. The two combined banks therefore have quotient (Z/2)^(c−1). At least c−1 additional integer rows are necessary to saturate the full rank, because each new row can impose at most one binary relation. This is attained by a named singleton column read in each of c−1 different triangles (these are coordinate probes, not a claim that a speed realizes them).

## The safe side by itself

In the no-empty-row family, the safe rows are the complements of the singleton and of the three edges of each triangle, up to repetition. Differences of the three edge-complement rows identify the three coordinate classes within each named triangle. Call their common generator x_i and call the singleton coordinate x_0. Now J=x_0+3Σx_i. Its singleton-complement relation is 3Σx_i=0 and each edge-complement relation is J−2x_i=0. Thus x_0=2x_i for every triangle. Put y_i=x_i−x_1, i>1. They have order at most two and the only further relation is

    3c x_1 + 3 (y_2+...+y_c) = 0.

Use the independent order-two direction y=y_2+...+y_c and c−2 other directions. The remaining presentation on (x_1,y) has rows (3c,3) and (0,2), so its first invariant factor is 1 (gcd of entries) and its second is 6c (absolute determinant). This gives the claimed group and explains why the complementary bank can introduce a new odd-primary defect by itself.

The smallest denominator-56 example has an empty bad row, so here the safe bank by itself already includes J. In this boundary case the safe bank equals the combined bank, hence it has exactly one factor 2, not the factor 12 predicted by the no-empty-row formula. Both are fixed-grid arithmetic statements, not bounds on lonely times in the unrestricted problem.
