# The sharp stochastic cost of deleting the Condorcet medians

[Hadamard's completion](https://github.com/eliottcassidy2000/math/blob/ef8d37d9506a2a96de6275bf7b0a8246397347d1/research/hadamard-gold32-minimal-comparison-median-completion.md) adds exactly 28 cyclic orientations to the 42-order bridge register, by replacing the large block C₆ × C₆ with Q₃ × Q₃. Start and bridge blocks are unchanged; the free tail, when present, factors out. [Euler's interval obstruction](https://github.com/eliottcassidy2000/math/blob/a69fe38e9f0fb5b7c89cb21be26d5a232c1b9c1c/research/euler-gold32-bridge-register-partial-cube-not-median.md) says the added orientations cannot simply be supplied by other orders. Instead ask for a retraction to the original register, fixing every order there.

* The sharp deterministic Lipschitz constant is **2**.
* The sharp stochastic Lipschitz constant in **expected comparison distance** is **4/3**.
* More precisely, let E be the greatest expected output distance on a completion edge, and P the greatest probability that such an edge expands beyond one comparison. The exact Pareto frontier, with both quantities minimized, is
  ```
  (E,P) = ((4+λ)/3, (2−λ)/3),    0 ≤ λ ≤ 1.
  ```
  Thus the minimax expected-distance rule has edge-expansion probability at least 2/3 somewhere. Optimizing that probability alone gives 1/3, at expected stretch 5/3.

The random rule is a **single shared random retraction**, not couplings chosen after seeing the queried pair. Since the completion is isometric in the comparison cube, the triangle inequality along an ambient geodesic inside it turns an expected edge bound into the same bound on expected stretch for every pair. The probability assertion is only for edges.

## Local lower bound, independent of how the retraction is built

Take one missing cyclic vertex z with the other triple transitive. Its three cube neighbors x₁,x₂,x₃ in that triple are all registered orders and are fixed, including when the tail is present. For any possible output y≠z, let d=d(y,z), and let m count the differing bits among the three triple coordinates. The three distances from y to xᵢ are m copies of d−1 and 3−m copies of d+1. Since d≥1 and m≤min(3,d), their sum is at least 4; at least one exceeds one; and the sum of the three distances **plus** the number exceeding one is at least 6. To see the last inequality, d=1 gives 6 or 9; d=2 gives 12−3m≥6; d≥3 gives at least 9.

After averaging over y, these give E≥4/3, P≥1/3, E+P≥2. The fact that at least one distance exceeds one also gives the deterministic lower bound 2 directly.

## Attainment simultaneously on the whole named graph

For each cyclic orientation of a named triple, sample a fixed correction for that orientation. With probability 1−λ choose one bit uniformly to flip, and with probability λ choose two bits uniformly to flip. Both possibilities lead to a transitive triple: precisely the two opposite vertices are cyclic. Leave valid triple orientations untouched and apply this independently in the two triple coordinates, with the same sampled table at every use. Outside the large block leave all registered orders untouched. This is consistent on the shared edge, which is already transitive.

An edge in the large Q₃ × Q₃ varies only one coordinate. If it joins a cyclic triple to a transitive neighbor, the one-flip rule yields distances (0,2,2) equiprobably, and the two-flip rule yields (1,1,3) equiprobably. If both triple orientations are valid, the edge is unchanged. A new cyclic orientation is not adjacent to any vertex outside the large block: it differs on both an internal and a separating comparison. Edges elsewhere and tail edges are unchanged in distance, since identical inputs to any triple correction use the same random table. All asserted inequalities are attained. A fixed one-flip choice for each cycle instead gives the deterministic stretch bound 2.

This is a finite instance of the [marked comparison and coherence atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the same named register has different optimal readouts depending on whether one prices distortion or its tail. It differs from [Shannon's actual-order convexification](https://github.com/eliottcassidy2000/math/blob/eda028f433d17d6767085170a10043a06cda4af1/research/shannon-gold32-median-convex-tournament-closures.md), which changes the target set instead of rounding the missing comparisons back into the original register.
