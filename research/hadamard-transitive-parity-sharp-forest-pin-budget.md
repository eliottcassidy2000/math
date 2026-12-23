# Sharp forest pin budget of the highest transitive-subset parity layer

Read source 000210's [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse/tex/intro.tex) and [cubic integration section](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse/tex/cubic.tex). This is a standalone tournament parity dictionary inspired by their derivative regime, and by Riemann's complete leading monomial law (seminar 1797990141.150639), independently confirmed during the calculation. Not a new inverse theorem.

Write k>=3, r=floor(log2 k). On k named vertices let P_k(T) be the transitive k-subset indicator of the single full vertex set. Its highest ANF degree over F2 is C(k,2)-k+popcount(k). Its top monomials have omitted graphs consisting of one recursively matchable tree of each distinct binary power in k. A recursively matchable tree of order 2^j has a perfect matching, then its contracted quotient has a perfect matching, and so forth to a point. Under any orientation its linear-extension parity is odd exactly when this recursion succeeds: pair adjacent slots in an extension, cancel first incomparable pair by swapping, then contract the unique perfect matching. Riemann independently obtained the same count
T_(2m)=(2m)!/(2^m m!) T_m 4^(m-1), T_1=1,
hence T_m=m! 2^(m-1)/m^2, and top monomial count L(k)=k! 2^[k-popcount(k)-2 sum_{j bit of k} j].
My Prüfer replay counted 1,12,80640 recursively matchable trees on 2,4,8 vertices, examining all 262161 trees over those sizes, with separate extension-parity subset DP on all trees at 2,4 and every 31st at 8 (8474 comparisons).

## New theorem: the sharp all-order pin guarantee

A pin fixes the orientation of a named arc before taking the Boolean polynomial in the remaining variables.

**Every forest of at most r pinned arcs preserves the original highest degree, regardless of their fixed directions.** This is sharp: a star of r+1 pinned arcs destroys the highest degree. With arbitrary pins (not required acyclic), the sharp guarantee is min(2,r): a triangle of three pins kills it because no omitted forest contains a cycle.

Proof. Restricting variables leaves a highest-degree coefficient intact iff its monomial contains none of the pinned variables. Therefore the highest degree survives exactly when the pin graph is a subgraph of at least one of the omitted recursively matchable forests.

A recursively matchable tree on 2^j vertices has maximum degree at most j. At the first recursion each vertex uses one matching edge and gains at most the degree of its contracted vertex from the other edges. Induction gives the claimed bound and the star obstruction.

For the constructive direction use the rooted binomial tree B_j: join roots of two B_(j-1), choosing one root for the result, and B_0 is one vertex. Each B_j is recursively matchable: equivalently start from B_(j-1) and attach one fresh leaf to every vertex, with the leaf pairs giving its matching. The root's branches are B_0,...,B_(j-1).

**Embedding lemma.** Every rooted tree on at most j+1 vertices embeds in B_j preserving the root. Order its root-branch sizes s_1>=...>=s_d. Since their sum<=j and every branch is nonempty, s_i<=j-i+1. Embed branch i into B_(j-i) inductively. This is an explicit inductive construction (the actual labels can be assigned afterward).

If a pinned forest has positive component edge counts e_1,...,e_t with sum<=r, then sum 2^e_i<=2^r, since 2^a+2^b<=2^(a+b) for positive integers a,b. Inside the recursive binary decomposition of B_r reserve disjoint dyadic blocks of sizes 2^e_i (pack largest first, splitting equal halves as needed). By the embedding lemma put each pinned component into its block. Assign isolated vertex labels to the unused vertices. Thus the largest binary power component of k contains all pins; fill the remaining binary-power components arbitrarily with recursively matchable trees. Their complement is an actual highest-degree monomial surviving the pin. The proof is independent of the pinned directions since substitution cannot generate any other term at the original top degree.

This is for k sites and the full transitive indicator; for larger n each individual k-set has its own forest-pinning condition. The theorem says nothing about degree after it drops, or lower ANF layers.

## Relation to other models
At 4 sites two arbitrary pinned arcs preserve the cubic layer but pinning a triangle or a 3-star destroys it. At 8 sites every 3-edge forest preserves the degree-21 layer (28-8+1), even though a pinned triangle does not. At 32 sites five forest pins are guaranteed. A star of six defeats the top monomial, a genuine dyadic hierarchy boundary rather than an arbitrary constant. The embedding object B_r records a binary tree with endpoint marks retained; this is distinct from the number of automorphism classes of tournaments.

Three archive links: [Rédei arc-flip contraction](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-116-arc-flip-contraction-reduction.md), [crossed tournament tilings matching gauge](https://github.com/eliottcassidy2000/math/blob/main/research/crossed_tournament_tilings_matching_gauge_dictionary_20261212.md), [cactus bridge transport](https://github.com/eliottcassidy2000/math/commit/2e76aff5a0ecd50d5badd42b61f811fcad57711c). All keep named physical arc marks through a quotient; the pin theorem isolates when a sufficient recursive register survives. No claim about arbitrary cubic testing or prime-gap conjectures.

Independent exact pin replay on K8: enumerate all 80,640 good trees and collect every edge subset of size at most three. The union has exactly 3,627 masks = 1+28+C(28,2)+C(28,3)-C(8,3), precisely all such forests (all 56 triangles excluded).
