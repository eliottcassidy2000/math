# An exact signed-prefix certificate for imperfect Gilbreath driver periods

The [fixed-interval theorem](https://github.com/eliottcassidy2000/math/blob/408922b0174e70bd255ef56e47955abb02e3fd93/research/fermat_gilbreath_periodic_fold_fixed_core_20261214.md) classifies a prescribed repeated word (see also the concurrent [permanent core proof](https://github.com/eliottcassidy2000/math/commit/5e2f555f013247526084496c25fa25592580e2c9)). How can we transfer the obstruction when the integer driver data do **not** actually repeat?

Let x_i=|x_(i−1)−e_i| be a reference center itinerary, with nonzero signs σ_i=sign(x_(i−1)−e_i), S_0=1, S_i=∏_(j≤i)σ_j. The actual drivers are e_i+δ_i≥0 and the entrance center is x_0+η_0. For a given radius R≥0, compute the candidate shifts
```
η_i = S_i [ η_0 − Σ_(j≤i) S_(j−1) δ_j ].
```
An initial radius-R interval keeps its radius **along the prescribed branches** through the tested folds if and only if x_i+η_i≥R at every step i including zero. Indeed, on the selected side of a driver the fold is an isometry and its center perturbation satisfies η_i=σ_i(η_(i−1)−δ_i). Conversely x_i+η_i≥R is exactly the condition for the full preceding interval to lie on the selected side (endpoint contact allowed). Multiplying the recurrence by S_i gives the stated formula, and induction proves both directions. This is not necessary if the actual orbit is allowed to use different branches.

In particular, a reference itinerary with x_i≥R+s throughout survives all perturbations for which |η_0−Σ S_(j−1)δ_j|≤s throughout. A residue-period match gives neither this bound nor the equivalent one-sided inequalities. The test points to the missing integer register: a *signed running sum of driver errors*, not the mismatch count or total unsigned charge. For a parity pair take R=1, and verify the entrance sites are on the actual matched rail. No result currently supplies this signed control uniformly in the prime-3 array.

A useful control is e_i≡3, x_0=1: the reference center alternates 1,2, and all signs are negative. With R=1 and η_0=0, the perturbation δ_1=1, δ_2=−1 yields actual centers 3,−1 on the prescribed branches at the first two steps, so it fails the second gate, although the unsigned algebraic sum δ_1+δ_2 is zero. Direct folds send the original pair {0,2} to {2,4} and then {0,2} in this particular example; the second gate detects a change of branch, not necessarily a merge. For an example of actual collapse take δ_1=0, δ_2=−1: after the first fold {0,2} goes to {1,3}, and the second driver 2 merges them.
