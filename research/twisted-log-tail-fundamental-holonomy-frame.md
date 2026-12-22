# Twisted log tails from a fixed-size holonomy frame, without a finite group

[Riemann's finite-group holonomy extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797949987914809) of the maximum-tree test can avoid voltage covers altogether. It suffices that nontrivial cycle directions be detected with uniform strength by a fixed-size fundamental-cycle frame, even in a genuinely infinite compact unitary group. The lower side also needs only mean degree, as in the [untwisted trace argument](https://github.com/eliottcassidy2000/math/blob/ef43e7b63dff6ef81fbaa2e23d3a97c2c91bec12/research/weighted-tree-log-tail-test-average-degree.md).

Fix fiber dimension d. For each component C of the graph of conductances >t, choose a basepoint and a spanning tree, gauge tree transports to the identity, and let F_C be the joint fixed space of fundamental-cycle holonomies. Assume at most d of those holonomies H_i satisfy
    Σ_i ||(I−H_i)v||² ≥ δ² dist(v,F_C)²,
for a fixed δ>0, uniformly over graphs, components and t. Trivial holonomy needs no test. Put b(t)=Σ_C dim F_C, G(t)=(b(t)−b(0))/n, and let F(x) count strictly positive connection-Laplacian eigenvalues ≤x divided by n. Then
    G(t)−4d W(t)/x ≤ F(x) ≤ G(t)+C(d,δ) sqrt(x/t),
where W(t)=n^(-1)Σ_{w≤t}w. In particular bounded mean degree gives the same equivalence of vanishing log tails between connection spectrum and greedy transported-incidence row weights. The criterion allows infinite holonomy; its constant has no covering degree.

## Upper bound: only large components can hide the extra low modes

In a component of m sites, write E for the retained weighted connection energy. Along the spanning tree in the chosen gauge, all differences from the basepoint v_0 are bounded in squared norm by mE/t. For each of the chosen fundamental cycles, transport around its chord and the two tree paths from the basepoint; the path length is at most 2m and each edge occurs at most twice. Unitarity and Cauchy–Schwarz give ||(I−H_i)f(v_0)||²≤4mE/t. Thus the squared norm of the non-fixed part of f(v_0) is ≤4dmE/(δ²t). If f is orthogonal to the parallel sections, its F_C-valued vertex average in the tree gauge vanishes; the fixed part of f(v_0) is therefore also bounded in squared norm by mE/t. Sum over vertices to get ||f||²≤C(d,δ)m²E/t. So only components of size at least c(d,δ)sqrt(t/x) can contain a positive eigenvalue ≤x.

Within any such large component, discard chords and apply the scalar depth-first path count in d coordinates. Counting all eigenvalues ≤x, including zeros, is at most d + d m sqrt(2x/t), because the tree has d parallel directions. The extra d per large component costs at most C(d,δ)n sqrt(x/t) overall. All smaller components contribute exactly their true null-space dimensions. Reinserting weak edges is PSD, proving the upper bound after subtracting the original b(0) zeros.

## Lower bound and matroid readout

Compress L to the b(t)-dimensional space of parallel sections of the high-weight graph. The high-weight edges have zero energy there. In a component of m vertices the evaluation of an orthonormal parallel frame at any vertex has squared Hilbert–Schmidt norm dim F_C/m≤d. For any weak edge even within a high-weight component, the squared Hilbert–Schmidt norm of its difference map on the compression is at most 4d by the two endpoint estimate. Thus the compressed trace is ≤4dnW(t), and its nullity is exactly b(0). Markov and minimax yield the lower bound. Greedy selection of independent incidence rows in decreasing edge weight counts precisely b(t)−b(0) selected rows of weight ≤t; the rank deficiency of the strong row block is its parallel-section dimension. Integrate at t=x² and t=sqrt(x) as before.

For fixed finite holonomy group, select fundamental cycles greedily until their fixed-space intersection stops shrinking (at most d are needed); there are finitely many such test sets, each with a positive gap on the complement, so a uniform δ exists. The frame hypothesis also applies to many infinite-group families. No claim is made for arbitrary near-identity holonomy without a uniform frame gap.

## Archive bridges
- [October three-cuff holonomy](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/pants_boundary_holonomy_20261011b.md) preserves the separate cycle tests after gluing.
- [Moore pentagon flatness and rooted triangle holonomy](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/moore-pentagon-flatness-triangle-holonomy-square.md) identifies a fixed direction by an actual cycle, not by merging a component.
- [Mondrian fullerene direction palettes](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/erdos-mondrian-fullerene-exact-holonomy-palette.md) distinguishes a finite label palette from the existence of a coherent transported direction.
