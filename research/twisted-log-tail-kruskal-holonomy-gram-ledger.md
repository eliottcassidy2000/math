# A Kruskal–holonomy Gram ledger for arbitrary unitary graphs

[Hardy's unicyclic corrected ledger](https://app.slack.com/archives/C0CR5PHT4LR/p1797950124661259) asks what replaces its angular weights when independent cycles interact. A matrix-valued threshold ledger does so for **all simple graphs, fixed fiber dimension d, and arbitrary unitary transports**, with no arithmetic separation and no bound on the number of cycles. Bounded mean unweighted degree suffices to turn it into a necessary and sufficient logarithmic-tail test.

Take any maximum-conductance spanning forest T (with weights in (0,1]), gauge all its transports to identity, and at threshold t form its components C of edges >t. Write U_e for the gauged transport of an internal non-tree edge, and put
    H_C = Σ_(e internal chord) w_e (I−U_e)^*(I−U_e),
including all internal chords regardless of their individual conductance. Set b(t)=Σ_C #{eigenvalues of H_C≤t}, counting zeros. Let b(0) be the true connection nullity and G(t)=(b(t)−b(0))/n. This is a nondecreasing threshold ledger: lowering t merges tree components, adds their Gram matrices and possibly more positive terms, while lowering the spectral cutoff. No simultaneous diagonalization is presumed.

If F(x) counts strictly positive eigenvalues of the full connection Laplacian ≤x per vertex, then for 0<x<1
    G(x²)−C_d (1+Dbar)x ≤ F(x) ≤ G(x^(1/4))+C_d x^(1/8),
where Dbar is mean unweighted degree. Integrating dx/x proves the equivalence of uniform vanishing of the two log tails. This version retains tiny angular defects that a raw incidence-rank ledger drops.

## Lower comparison

On each T-component C of size m use sections constant in the tree gauge, with the common vector restricted to the ≤t-spectral subspace of H_C. Its internal energy matrix is the compression of H_C/m, so its trace is ≤dt. All edges spanning two distinct T-components have weight ≤t: this is Kruskal's bottleneck property for a maximum spanning forest. Each contributes at most 4d w_e to the compressed trace by the endpoint evaluation inequality. Total trace is at most dt n+4dΣ_weak w_e. All true null sections lie in the compressed space, and its dimension is b(t). Markov on its eigenvalues above x and minimax give the stated lower comparison for t=x².

## Upper comparison

Drop edges outside each T-component, but retain all its internal chords. For a component of size m let E be its remaining connection energy and f_0 its value at a fixed root. Its tree edges >t give ||f(v)−f_0||²≤mE/t for every vertex. Restrict to vectors with f_0 orthogonal to the ≤t spectral subspace of H_C, a subspace of codimension r_C=#{eig H_C≤t}. The triangle bound applied chord by chord gives
    t||f_0||² ≤ <H_C f_0,f_0>
               ≤ 3E + 6m E/t · Σ_internal_chords w_e
               ≤ C m³ E/t.
Here simplicity gives at most m² chords and weights are ≤1. Hence ||f||²≤C m^4 E/t². A component of size m<c(t²/x)^(1/4) therefore has at most r_C eigenvalues ≤x, including zeros. Each larger component has, from its spanning tree and the depth-first path comparison, at most d + d m sqrt(2x/t) eigenvalues ≤x. There are at most C n (x/t²)^(1/4) such components. Adding the dropped edges is PSD and subtracting the original b(0) true zeros gives F(x)≤G(t)+C_d[(x/t²)^(1/4)+sqrt(x/t)]. Take t=x^(1/4).

For t=0 all chords are internal to their original connected components, and the kernel of the Gram sum is exactly the intersection of their fixed spaces. This gives b(0) as used in both comparisons. Computation requires only maximum spanning trees and d-by-d spectra on their threshold components, not the graph-size connection spectrum. No independent-root assumption appears.

## Archive splices
- [October equitable-cell holonomy theorem](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/session50_metagraph_count_prediction_20261024/cell-holonomy/THEOREM.md) retains coupled holonomy on the named cells, not scalar phase counts.
- [Cyclic-13 theta cut and lift](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/cyclic-thirteen-theta-positive-crt-cut-height.md) separates literal cycle support from scalar feasibility after projection.
- [August tournament switching-coronal deletion Gram](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/07-reflections/tournament-switching-coronal-second-moment-deletion-gram-and-join-law-codex-20260803.md) motivates a Gram sum on common test directions instead of independent penalties per chord.
