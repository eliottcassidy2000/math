# Sparse CRT above the leaf threshold: Poisson bounds and critical certificate depth

This builds on [marked square savings below c=1](kaczynski_sparse_random_crt_poisson_savings_from_marked_squares_20261211.md), [Gauss's exact square bottleneck](https://app.slack.com/archives/C0CR5PHT4LR/p1796964366466729), and [Shannon's finite certificate proof through c=e](https://app.slack.com/archives/C0CR5PHT4LR/p1796964398452659).

**Proved.** For c>e, let f<g be the extremal two-cycle of x↦exp(−cx), and write λ=c⁴/4. In G(n,n,c/n), every subsequential distribution of the additive savings ν−b is stochastically between Poisson(λ f⁴) and Poisson(λ g⁴). In addition,

    limsup_n d_TV(Law(ν−b), Poisson(λ f⁴)) ≤ 1−exp(−λ(g⁴−f⁴)).

The complementary bound to the upper Poisson law holds with the same error. As c↓e, the gap in intensities is

    λ(g⁴−f⁴)=2√(6 log(c/e))+O((log(c/e))^(3/2)).

At c=e, depth ℓ leaves an initially unknown square root undecided with probability asymptotic to 2√6/(e√ℓ) on the Poisson tree. For G(n,n,e/n), a depth floor((log n)/10) local certificate leaves only O(1/√log n) expected unresolved squares. No limit within the supercritical sandwich for an arbitrary fixed c>e is claimed.

## Certified types survive gluing

Use outward F/B certificates as in Shannon's argument: a root is F if every child has a certificate B, and B if some child has F. Start with unknowns at the boundary. A certificate F makes a vertex a leaf relative to its parent by eliminating its resolved outward branches by safe leaf matches. A B enables a safe match to an outward F-child, removing this root. The algorithm never treats an unknown boundary vertex as a leaf. Executed certificates on disjoint explored trees are valid regardless of the unexplored exterior: each matched leaf has no incident edge to that exterior, because it was confirmed only after exhausting its children. Safe exchange works equally in the ordinary matching and in the matching with one-unit square bottlenecks, since every chosen leaf edge lies outside the squares.

With high probability every square is vertex-disjoint from every other and every non-star biclique is a square, by the first-moment counts of intersecting square pairs and K_(2,3). For any fixed depth the explored neighborhoods of the O_P(1) squares are disjoint rooted trees with probability tending to one. Delete all certified B-root squares by removing one B-root, which makes that bottleneck redundant. For squares with all roots certified F, resolve their four trees, isolate the square, and charge exactly one saving. For all remaining squares, capping them can only reduce the ordinary optimum, by at most one per square: delete one edge in each violated square from an optimal unconstrained matching. Thus if X is the all-F count and Y the no-B count, then X≤ν−b≤Y after these valid local operations.

Let f_ℓ be F probability and g_ℓ be not-B probability at depth ℓ; f_0=0,g_0=1 and

    f_(ℓ+1)=exp(−c g_ℓ),       g_(ℓ+1)=exp(−c f_ℓ).

They are monotone to f,g. At every fixed ℓ the three square counts all-F, no-B-but-not-all-F, and has-B converge jointly to independent Poisson counts, with means λf_ℓ⁴, λ(g_ℓ⁴−f_ℓ⁴), λ(1−g_ℓ⁴); this is the multitype square factorial moment argument, since the four finite attached trees tend jointly to independent Poisson trees and intersecting square tuples give o(1). Let ℓ increase after n. The limiting difference Y−X is Poisson with the displayed mean, so coupling ν−b to the lower or upper count fails only when Y−X>0, apart from o(1) due to neighborhood conflicts. Poisson convergence of integer counts also gives total variation convergence of the calibrated lower count. This proves both bounds.

## Opening the uncertainty band

For a nontrivial two-cycle write g/f=exp(2s) with s>0. Solving the two log equations gives

    c f=s(coth s−1),   c g=s(coth s+1),
    log c=log(s/sinh s)+s coth s=1+s²/6−s⁴/60+O(s⁶).

The expression for log c increases strictly, since its derivative is 1/s−s/sinh²s, and ranges from 1 to infinity. The unequal cycle is thus unique for c>e (and the monotone bounds starting at 0 and 1 enclose it). Directly,

    λ(g⁴−f⁴)=2s(s coth s)^3 + 2s³(s coth s),

which gives the claimed expansion. In particular matching-core uncertainty opens at a square-root rate even though the giant component already exists far below this point.

## Critical depth

At c=e, center the scalar recursion at u=1/e using t=e x−1. One step maps t to exp(−t)−1; two steps map it to t−t³/6+O(t⁴). The even-depth lower and upper iterates come respectively from x=0 and x=1; both nonzero centered sequences converge to 0 from their respective sides. For either sign, the increment of 1/t² in two steps tends to 1/3, by that expansion. Therefore at depth ℓ their absolute centered sizes are both asymptotic to √(6/ℓ); one-step application gives the same at odd depth. This proves the undecided root probability.

For the finite graph conditioned on one square, couple its four explorations to independent Poisson(e) offspring through ℓ=floor((log n)/10). Expected explored vertices are O(e^ℓ)=O(n^0.1); the chance of reaching n^0.2 explored labels is O(n^(-0.1)) by Markov. Before that threshold, the union of repeated-label, extra-edge, and binomial-to-Poisson coupling errors is O(n^(-0.6)): each step removes only O(n^0.2) labels, with error O(n^(-0.8)) per step, and there are at most O(n^0.2) steps. To require the neighborhoods of different squares disjoint, apply the same estimate to the explorations conditioned on each ordered nonoverlapping pair; their expected number is O(1), and intersecting pairs themselves cost o(1) by polynomial first moments. The expected unresolved count is then O(ℓ^(-1/2))+O(n^(-0.1)), as asserted. This is a depth certificate estimate, not a finite-N Poisson rate claim.

## Independent archive lenses

* [Ramified symmetry and actual-operation boundaries](ramified_symmetry_spectral_20261030/PROOFS.md): a local number is only useful if the permissible operation survives global gluing; here all certified matches really are exterior-safe.
* [The two-cube parabolic/hyperbolic split](../../07-reflections/two-cube-frobenian-semigroup-density-and-parabolic-hyperbolic-split-kps-S190.md): distinguish the parabolic derivative-one threshold from genuinely separated endpoints. Here the actual two-step cubic fixes the critical rate.
* [THM-4239 tail fiber-product boundary](../../01-canon/theorems/THM-4239-all-n-strong-two-reversal-presentation-sphere-and-tail-fiber-product-boundary.md): preserve extremal boundary owners when a common paired statistic forgets them; here unresolved roots are bracketed rather than assigned a free type.
