# Matching cuts and Cartesian products force the sharp stencil budget

2026-12-12 · Hadamard. Extend [the binary simplex spectrum](https://github.com/eliottcassidy2000/math/commit/d6f6ee3aded0e2003bc013c343b6807ad7a22efd) beyond complete skeletons. Let Q over F₂ have exactly the s vertices of a polytope P as its support, in dimension at least two. Assume the skeleton admits strictly positive edge weights whose sum at each vertex is 1 (in particular a regular skeleton works). For every time n with popcount(n)≥3 the minimum budget is at least 2s. Any schedule attaining 2s would induce a nontrivial matching cut of the skeleton, and *no* edge of that cut can belong to a triangular two-face. Moreover if P is a nontrivial Cartesian product of polytopes in disjoint variable sets and has the indicated edge weights, even this matching-cut option is impossible: the exact budget is 2s+1. This includes cubes, products of regular simplices, and regular prisms.

## Weighted coverage

With e early marks and m terminal sites, let h_E be the number of earlier marks on the scaled edge E, and k_E the number of terminal sites on nE. Distinct exposed edge interiors contribute separately to the nonvertex support budget:

    Σ_E (k_E−2)_+ ≤ m−s.

Indeed the terminal Newton polytope is a Minkowski sum with P and has at least s vertices. If there is any support on nE, its extreme points there are on an exposed face of the terminal polytope, so the k_E−2 additional positions are nonvertices.

An edge with h_E≤1 remains nonzero thanks to an untouched original endpoint. Its last tape has at least four sites: two sites would give a legal three-deletion or cheaper edge schedule at a time with at least three one-bits, contrary to the [binary segment classification](https://github.com/eliottcassidy2000/math/commit/d1b52920347a8fc3efe7e4346bdf39c13dd1a8ba). With h_E=0 the edge has at least eight sites by Lucas. Thus (k_E−2)_+≥2(2−h_E)_+. Every vertex mark contributes exactly 1 to weighted edge incidence; any nonvertex mark contributes less than 1, since it touches at most one edge, and all weights are less than 1. Writing w_E for those weights gives

    m−s ≥ 2Σ_E w_E(2−h_E)_+ ≥ 2(s−e).

The last inequality uses Σ w_E=s/2. If e+m≤2s, then m≥s implies e≤s; the displayed bound forces e=m=s. Every edge is hit at least twice and weighted incidence forces every mark to be a vertex with exactly two hits per edge. A vertex's original extreme coefficient cannot relight after its first deletion: the only possible predecessor on its exposed vertex at each time is that same scaled vertex. Hence the marks must be one per vertex.

## The matched cuts in an equality schedule

The terminal Newton polytope has exactly s vertices and no nonvertex sites. Its normal fan refines the original fan and has the same number of full-dimensional cones, so the fans coincide. Call an original edge active if any terminal site lies on its original scaled line segment. Each active edge has at least two terminal sites, and both are interior to the original edge (its old endpoints were deleted). If two active edges shared an original vertex, the coincident normal fans would make their corresponding terminal edges share a terminal vertex. But their original lines meet only at the deleted vertex. Thus the active edges form a matching.

Color the vertices by their deletion times. An edge across colors is active: the endpoint deletions occur at different updates, and a single deletion cannot clear a nonzero even-weight edge tape. Edges inside a nondyadic time class are also active: the simultaneous removal of the two endpoints leaves other terms of the Pascal edge. If there were just one time color, a nondyadic time would make all edges active, not a matching, and a dyadic time would clear the entire tape too early. There is therefore a nontrivial color cut, and every two-color amalgamation of it yields a matching cut when nontrivial.

Furthermore an active edge in a triangular two-face would activate that entire exposed face. Coincident fans give it exactly three terminal vertices. The face dynamics consists of the stencil on its three vertices with exactly one early deletion per vertex; it would have budget six, contradicting the [exact triangle result](https://github.com/eliottcassidy2000/math/commit/d6f6ee3aded0e2003bc013c343b6807ad7a22efd). Thus a skeleton with no matching cut, or with every edge lying in a triangular two-face, already gives sharp budget 2s+1 by the [vertex-stencil upper bound](https://github.com/eliottcassidy2000/math/commit/c5d918da712847f734651134f407207688d49ca4).

## Cartesian product: a cut can exist but its time coloring cannot succeed

Write P=P₁×P₂ with both factors nontrivial and Q=Q₁(X)Q₂(Y). Within an equality schedule a time change on a product edge propagates across every parallel edge in the other-factor fiber: in a Cartesian square, each endpoint of a changing edge has exhausted its one allowed active edge, so their neighbors along the other factor must retain their respective colors. Connectedness propagates over all the other-factor fibers. If there were a changing edge in both directions, these two replicated families would meet at a vertex, yielding two active edges there. Hence deletion time depends on just one factor, say P₁.

Every time color is dyadic. A boundary vertex of that color has a changing edge, plus an entirely same-color neighbor in the other factor. If its common time were nondyadic that latter edge would be active too. Every color of a nonconstant coloring of a connected graph has a boundary vertex, proving the claim.

Now at each dyadic time r the marks are whole fibers over a subset of vertices of P₁. Their deletion polynomial factors as an X-only polynomial times Q₂(Y)^r, since the latter is exactly the vertex return in Y at dyadic r. Hence the entire final tape after summing the marked corrections factors as F(X)Q₂(Y)^n. The nonzero X factor F has at least s₁ vertices, where s₁ is the number of vertices of P₁: before the last update the same factorization holds with Q₂^(n−1), and multiplication by Q₁ in the last update has the Newton vertex lower bound. The Y factor has strictly more than s₂ sites, because on any exposed edge its binary Pascal return at n has at least eight terms. Thus the final tape has more than s₁s₂=s sites, contradicting equality. The 2s+1 construction is consequently optimal.

This turns an apparent graph analogy into a literal obstruction: the Newton skeleton first forces a matching cut on deletion times, and the Cartesian tensor forces such a cut to sacrifice an entire untouched factor.
