# Erdős #151: module reduction and exact substitution

Write β(G) for the largest vertex subset containing no maximal clique of G of size at least two. The [open Erdős #151](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean) asks β(G)≥H(|G|), where H(n) is the smallest independence number of a triangle-free graph on n vertices. Subadditivity H(a+b)≤H(a)+H(b) follows by disjoint union of two triangle-free minimizers. The results below are not the unrestricted conjecture.

## Proper modules cannot contain an edge in a smallest counterexample

A module W is a set such that each vertex outside W is adjacent to all of W or to none. Let K be the induced graph on the nonisolated vertices of G[W] and G' the induced complement of those vertices in G (retaining the isolates of W). Then

    β(G) ≥ β(K)+β(G').

Choose maximizing clique-avoiding subsets in K and G'. A maximal clique of G that touches K meets W in a nontrivial clique maximal in G[W]: if it used just one nonisolated vertex there, its neighbor in W could be added by the module property. That clique in W lies wholly in K and is maximal there. Thus it is missed by the first subset. A maximal clique that avoids K stays maximal in the induced graph G', and is missed by the second. If W is proper and has an edge, both graphs are smaller; subadditivity excludes G as a minimal counterexample.

In particular every smallest counterexample is an independent false-twin blow-up of a prime quotient. Group vertices by identical open neighborhoods. Each group is independent. A proper quotient module with an internal edge would lift to a proper edged module of G. If such a quotient module is independent and has two vertices, those vertices themselves are false twins, impossible after quotienting. Thus proving the inequality for weighted independent blow-ups of prime cores is enough; this is stronger than reducing to unweighted prime graphs.

## Exact substitution formula and a class closed under it

Let a base B have no isolated vertices and let G_i be nonempty substituted blocks. Take complete joins across base edges. Write K_i for the nonisolated part and t_i for the number of isolates in G_i; put b_i=β(K_i) with the empty convention. A chosen vertex set is active on i if it contains a full maximal clique of G_i, including its singleton isolates. Every nontrivial maximal clique of the substituted graph is exactly a maximal base clique with one independently chosen maximal clique in each substituted block. Consequently

    β(B[G_i]) = Σ_i b_i + max_{S clique-avoiding in B} Σ_(i∈S) (|G_i|−b_i).

Inactive blocks contribute at most b_i; active ones can be filled without creating a completely active base clique. Isolated base vertices are handled separately by disjoint union.

A sufficient certificate for B is a spanning triangle-free edge subgraph Q that hits every nontrivial maximal clique of B in an edge. If each K_i satisfies the inequality, blow up vertex i of Q to an independent set of size t_i. Any independent set in this blown-up Q projects to a clique-avoiding base set, and earns at least its size in the maximization because |G_i|−b_i≥t_i. Therefore β(B[G_i])≥ Σ_i H(|K_i|)+H(Σ_i t_i)≥H(Σ_i|G_i|). This certifies mixed blocks with isolated and nonisolated vertices and does not identify a choice of base edge coloring with the actual vertex-transversal condition.

## A separate planar-incidence certificate in the K4-free case

For a K4-free graph, regard each triangle as a not-all-equal constraint on its three edge variables. Repeatedly peel a constraint having a private edge variable. If the remaining triangle-edge incidence components are planar, replace each degree-three triangle node in a plane drawing by a small triangle between its three variable neighbors (allow parallel edges and then simplify). Four-color the resulting planar graph on the variables and merge the four colors in pairs: each constraint sees three distinct colors and hence both merged colors. Restore peeled constraints in reverse order by choosing their private edge to avoid monochromaticity. The red class, together with all original edges belonging to no triangle, is triangle-free and meets every nontrivial maximal clique. This gives the #151 inequality in that class, without requiring the underlying graph itself to be planar or the original triangle codegrees to be small.

The reduction to prime cores and the last certificate handle different obstructions. One restricts how a smallest counterexample can decompose; the other solves a specific incidence geometry. Neither covers all prime cores.
