# Optimal known-pair pruning for the typed half-slot test

Riemann's [untyped two-contact pruning](https://github.com/eliottcassidy2000/math/blob/eabb06a088adecc26766f7bab878fc92462461e9/research/erdos151_two_contact_pruning_bmatching.md) cannot improve its half-slot branch. The [typed mixed-support cut](https://github.com/eliottcassidy2000/math/blob/75be5fbe985f94aacfe78fd255b546e0f0f90d7d/research/erdos151_typed_shadow_mixed_support_cut_20261214.md) changes that. For each hypothetical simple-parent mask, **a single residual max-flow optimizes every known degree-two pruning choice in the typed half-slot branch**. This is not claimed for the full ledger with the repeated-pair cap and individual same-side supports.

## Statement

Fix a shadow choice and a hypothetical simple-parent split P,N. Let L_i be contact upper bounds, u the eligible outsider count, X=Σ_(i∈N)L_i, T=3u−2|P|−ΣL_i, and H an upper bound on the number of simple–simple supports. Let b_ij be the indicator of an allowable mixed support (a link nonedge). Let a_ij count the *known available* exact-two outsiders on the mixed pair ij, and η_j count all known exact-two outsider contacts at j to outsiders with both parents in N, with multiplicity. A pair meeting a simple parent cannot repeat or be a link edge under failure, so a_ij≤b_ij; if not, the mask is already excluded.

Form a residual bipartite flow with:
- source capacity L_i−1−Σ_j a_ij at each i∈P;
- sink capacity L_j−η_j−Σ_i a_ij at each j∈N;
- mixed arc capacity b_ij−a_ij.

Denote its value by ν, and put a=Σ a_ij. Then the best certificate in this branch, over all removals of the known exact-two outsiders, is
```
2T > 2H + X + a + ν.
```
If a residual capacity is negative, the corresponding already known contacts plus the required simple mate exceed the budget, excluding the mask directly.

## Why this cut optimizes pruning

Fix a source-side subset B⊆P in the mixed cut. If D is the set of pruned outsiders and p=|D|, the quantity to minimize on the right of the doubled certificate, apart from 2H, is
```
2p+X(D)+Σ_(i∈P−B)(L_i(D)−1)+Σ_(j∈N) min(L_j(D), b(B,j)),
b(B,j)=Σ_(i∈B)b_ij.
```
Here T changes to T−p, since a pruned exact-two outsider removes its two contacts but no simple mate. The half-slot bound itself follows because q mixed plus g nonsimple supports use q+2g≤X(D), hence q+g≤floor((X(D)+q)/2).

A same-side N,N deletion cancels its own cost against two lost slots in X and can only reduce the last sum. For a mixed deletion from P−B, one slot is lost in X and one in the explicit simple-side cost, again cancelling its cost and possibly reducing the last sum. Include **all** deletions of those two classes. In contrast, a mixed deletion from B costs one net unit before the last sum, where it saves at most one. A P,P deletion also cannot help because its two lost slots save at most two in the explicit sum. Omit both classes without loss. These comparisons hold in every partial configuration, so they prove an optimum, not merely a greedy estimate.

After these deletions the minimized value at fixed B is
```
X + Σ_(i∈P−B)(L_i−1) +
Σ_(j∈N) min(L_j−η_j−Σ_(i∈P−B)a_ij, b(B,j)).
```
Move Σ_(i∈B)a_ij out of each minimum; the residual minimum has exactly the capacities in the statement. Minimizing over B gives X+a+ν by max-flow/min-cut. Thus the flow returns an optimizing cut and the corresponding explicit pruning, while the mask stays unchanged. The integer comparison is strict; equality does not prove a safe swap.

## A strict gain over both unpruned typed and untyped cuts

Consider a local ledger with no forbidden mixed pairs, u=10, four simple parents of raw capacities (4,4,3,3) and two nonsimple parents of capacities (1,1). There is a known exact-two outsider on the nonsimple pair. Then T=6, H=4, X=2. The unpruned typed mixed flow has value 2 and the doubled inequality is equality. The untyped pruning also has no gain: the two largest raw capacities lie on the simple side. The residual mixed flow has value zero (both sink capacities are consumed by the known pair), and pruning that one outsider gives T'=5 with only four slots for simple supports. This is an abstract contact ledger, not a claim of a new host family.

Archive draws: [Turán's tournament independence inequality](https://github.com/eliottcassidy2000/math/blob/917c3c2c372abd8567c50a2dd742b0e42f79e776/07-reflections/ulc-turan-unconditional-proof.md) for using a structural ceiling rather than a nominal pair count; [Gaussian–Farey two-scale light-cone ranks](https://github.com/eliottcassidy2000/math/blob/5c11248f3481e8c17027a2a070953d6df2c995b1/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md) for distinguishing a scale change from a loss of information; [joint rooted port responses](https://github.com/eliottcassidy2000/math/blob/7d5c27c1f53ef90f2da1efad4793b90f53a75cd5/04-computation/experiments/joint_port_bisimulation_20261026/atom_responses_7.out) for retaining the two actual ends of each connection. Full Erdős #151 remains open.
