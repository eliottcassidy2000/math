# The maximum-tree log-tail test needs bounded mean degree, not maximum degree

[Euler's weighted graph comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797949848102679) uses a maximum degree D. The same equivalence of vanishing logarithmic tails holds under bounded **mean unweighted degree**, with no degree moment beyond that. A uniformly bounded *weighted* degree does not suffice.

For a connected n-vertex weighted graph with 0<w_e≤1 write F(x)=n^(-1)#{0<λ(L)≤x}, and let G(t) be the normalized number of maximum-spanning-tree weights ≤t. Set W(t)=n^(-1) Σ_{w_e≤t} w_e. The following deterministic estimates need no degree bound:
    G(t) − 2 W(t)/x ≤ F(x) ≤ G(t)+sqrt(2x/t).
The upper estimate is Euler's: keep a tree in each component of the graph of edges >t, pull back along the depth-first walk, and use the path eigenvalue count. The lower estimate comes from compressing the quadratic form of L to functions constant on the >t-components. With normalized component indicators, its trace is the sum over weak intercomponent edges e of w_e(1/|C_e|+1/|C'_e|), at most 2nW(t). It has exactly one zero eigenvalue since the original graph is connected. Markov's inequality on its eigenvalues and minimax in the original space now give the lower estimate: Kruskal counts c−1 small tree weights when there are c components.

Write Dbar=2|E|/n. With t=x² in the lower estimate and t=sqrt(x) in the upper estimate,
    G(x²)−Dbar x ≤ F(x) ≤ G(sqrt(x))+sqrt(2)x^(1/4).
After integrating dx/x over (0,ε), the G terms become (1/2) times the tree log tail at ε² and 2 times the tree log tail at sqrt(ε). The two errors vanish uniformly when Dbar is bounded. More generally it suffices that W(t)=O(t^β) uniformly for some β>0: choose t=x^a with aβ>1 on the lower side. Thus infinitely large local degrees are compatible with the test.

## Failure under bounded weighted degree alone

Take a unit path on n−k vertices, a k-clique with every edge weight 1/k, and one unit bridge between them; k=floor(n/log n). All weighted degrees are uniformly bounded and the graph converges locally to the unit line because the clique occupies o(n) vertices and has only one port. The maximum tree uses k−1 clique edges of weight 1/k, with normalized log tail tending to 1 as n→∞ for every fixed cutoff in (0,1).

The Laplacian log tail nevertheless vanishes: before the bridge there are only two zero modes, the clique's positive eigenvalues are all 1, and the path has the usual O(sqrt x) normalized low count. Rank-one PSD bridge addition can introduce at most one additional positive eigenvalue below any x<1 relative to that count. Its possible log cost is O(log n/n), because the graph has a spanning tree with minimum edge weight 1/k and a depth-first path comparison gives minimum positive eigenvalue ≥c/(k n²). Therefore the small spectral tail is O(sqrt ε)+o(1) while the maximum-tree tail stays positive. This also shows why adding a bounded amount of weighted degree at each site does not control how many weak edges can share the same spanning-tree load.

## Archive splices
- [Pascal central-edge logarithmic lower gap](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/euler-pascal-central-edge-effective-log-gap.md) distinguishes a logarithmic diagnostic from a pointwise power bound.
- [Gilbreath minimum-fence repair filtration](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/euler-gilbreath-minimum-fence-repair-filtration.md) keeps the exact component count at each threshold.
- [Gewirtz isolated defect component trace surplus](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/moore57_gewirtz_isolated_defect_component_trace_surplus_20261211.md) motivates budgeting a component compression by trace rather than its largest site.
