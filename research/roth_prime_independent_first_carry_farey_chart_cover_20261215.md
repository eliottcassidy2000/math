# Prime-independent first-carry charts are a pruned Farey matching

This joins [Weil's two fixed charts for one primitive Roth input](https://github.com/eliottcassidy2000/absolute-shtuka/blob/63031b41b9f7fdefdbd6dd8230fa5b622de49f5b/notes/first-roth-carry-marked-rational-fiber-and-two-integral-charts.md) to [the single-prime chart atlas](https://github.com/eliottcassidy2000/math/blob/ca27e4a15c0002df824246780bcf69febc44d33a/research/roth_first_witt_carry_exact_rational_chart_cover_number_20261215.md). Here choose the list of integral charts **before** the residue prime. The data are a finite set V of distinct primitive rational projective directions, each a nonroot of the fixed integral homogeneous form F of degree d≥2. The goal is to cover V modulo every sufficiently large prime using a *fixed* list of unimodular charts with the normalized first carry. No claim is made that the released marked axes can be rebased.

## Exact optimum

Build the verified-pair graph G_F on V. Keep the Farey edge {v,w} iff
```
|det(v,w)| = 1,
∇F(v)·w ≠ 0 and ∇F(w)·v ≠ 0.
```
Write ν for the maximum matching size. The exact minimum number of fixed charts is **|V|−ν(G_F)**.

For the upper bound take one oriented unimodular basis for each matching edge. Each of its two nonroot axes has a nonzero directional derivative by design. Off the finite set dividing the evaluations or these derivatives it works at both inputs, by the first carry unit criterion. For each unmatched v choose any unimodular transverse w, and choose w or w+v so that its derivative does not vanish over Q; the two derivatives differ by dF(v)≠0. This uses just one chart per unmatched vertex in the cofinite-prime model. One can make the exceptional set explicit by multiplying the input evaluations and the chosen directional derivatives.

For the lower bound start with any successful finite chart list. Ignore primes dividing the form evaluations or any nonzero determinant between a named direction and an axis from the charts. Every remaining named direction is a nonroot at a good prime and can be covered only if it coincides with a chart axis already over Q. A zero rational derivative at that axis is never repaired by reduction. Hence each chart covers at most one vertex or the endpoints of an edge of G_F. Assign each vertex to one chart that covers it; the two-vertex assigned charts then give a matching. If there are k charts, k≥|V|−ν. This proves the claimed optimum. Allowing arbitrary nonzero integer chart determinants replaces the Farey edge by a determinant-nonzero condition, but adds their prime divisors to the exceptional set.

## Which Farey edges can be deleted?

For primitive v=(a,b), put g_v=gcd(F_X(v), F_Y(v))>0. Its unique forbidden outgoing projective direction is the primitive tangent
```
w_v = (F_Y(v), −F_X(v))/g_v.
```
Its absolute Farey determinant with v is **|dF(v)|/g_v**, by Euler's identity. An outgoing test can delete a Farey edge only when this integer is 1. In particular each vertex designates at most one outgoing deletion, regardless of degree. For F=X^d+mY^d with m a nonzero integer the test is explicitly
```
|a^d + m b^d| = gcd(a^(d−1), m).
```
For the clean even Fermat case m=1, the only such directions are the two coordinate axes; both directional derivatives across that axis pair vanish. Thus for that form the prime-independent cover is governed by the ordinary finite Farey matching with just the edge 0–∞ deleted whenever both axes were included. For V={0,1,∞} the optimum is two charts, but for V={0,∞} it is also two rather than one. This gives a control on why integrality over each fixed prime does not supply one prime-independent two-axis frame.

The [marked projective overlap card](https://github.com/eliottcassidy2000/abstract-structures/blob/55e6819d828719dc99c1c898330a9a50296f5966/abstract-concepts/wild-projective-overlap-covariance-repair.md), [digit-state cost translation](https://github.com/eliottcassidy2000/translations/blob/d7c4d430095bc036eeee5e6d38bc8be217965dfa/gilbreath/window-carry-histogram-to-minimum-cost-digit-automaton.md), and [absolute reconstruction docket](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) distinguish a useful chart cover from transport of the marked relations. The [first-Witt graph presentation lift](https://github.com/eliottcassidy2000/math/commit/ba03dedcc831cbde7809dbded8535d49dadeabc6) does keep the original axes, but remains a separate bounded-row problem.
