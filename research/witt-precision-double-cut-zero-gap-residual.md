# One doubled cut and an exact zero-gap test for Witt precision

This is for the finite radius tables of the [layered digit-loss LP](https://github.com/eliottcassidy2000/math/blob/5ed5fadbbe10df2b35bab8f234c3fe4ecc240b32/research/witt-clock-digit-loss-layered-cut-and-half-integrality.md), including nonbipartite conflict graphs. The LP itself needs only one directed cut. The *same residual network* then decides whether its lower bound already equals the exact integer optimum, and which digits the LP truly forces to remain fractional.

Let a slot \(a=(i,t)\) denote the decision \(y_a=[k_i\le t]\), with nonnegative weight \(c_a\). Use breakpoint compression if desired. Duplicate every slot as \(a_L,a_R\), with loss variables \(l_a,r_a\) of weight \(c_a/2\) each. Put a copy of each monotonicity condition on each side. Replace a conflict \(y_a+y_b\ge1\) by both \(l_a+r_b\ge1\) and \(l_b+r_a\ge1\). For fixed slots impose the fix on both copies.

If \(y\) is LP-feasible put \(l=r=y\); if the doubled variables are feasible average \(y=(l+r)/2\). This preserves objective in both directions, including hard fixes. Complement the right variables, so the cut variables are \(x_{a_L}=l_a\) and \(x_{a_R}=1-r_a\). All monotonicity and conflict requirements now become implications, and fixed slots become pins. A minimum weighted directed cut produces a Boolean doubled solution, hence an optimal half-integral \(y\). This is the ordinary vertex-cover double-cover method with the extra along-clock implications retained.

## Test the integrality gap without solving the integer optimization

After a maximum flow, the possible source sides of minimum cuts are exactly the sets containing \(s\), omitting \(t\), and closed under the positive-capacity residual arcs. Write a Boolean variable \(x_v\) for each vertex's side. Every residual arc is a binary implication. An averaged LP optimum is integral iff its two *loss* copies agree; in cut variables that is
\[
x_{a_L}=\neg x_{a_R}
\]
for every slot. These relations are two binary clauses per slot. Add the fixed source and sink, then solve 2-SAT. If satisfiable, recover the minimum cut and an exact optimal integer precision vector and glue its frame. If unsatisfiable, the two contradictory implication paths for a literal and its negation certify a strictly positive gap; no further flow is needed. This tests **zero gap**, not arbitrary integer optimum. With rational additive costs all operations are on a graph of size linear in the compressed layered input.

For necessity, any integer optimum equal to the LP value duplicates to an optimal doubled cut satisfying all the complementary side conditions. For sufficiency a cut satisfying those conditions averages to an actual integer profile. A unit-cost triangle at one digit is the smallest familiar failure: LP \(3/2\), integer \(2\). The test also accepts nonbipartite cases when costs make the fractional obstruction irrelevant, e.g. a triangle of weights \(1,1,3\).

## Detect the digits that every LP optimum leaves at one half

For a *single* slot \(a\), forcing \(y_a=0\) amounts to pinning \(a_R\) on the source side and \(a_L\) on the sink side. This is feasible among minimum cuts iff there is no residual path from \(\{s,a_R\}\) to \(\{t,a_L\}\). For \(y_a=1\) swap the pins. If both tests fail, every Boolean doubled optimum averages to \(1/2\) at that slot. Since the relaxed doubled system is an integral cut polytope, every fractional doubled optimum is a convex combination of optimal cuts. Every LP optimum therefore has **exactly** one half in this slot. Conversely, a successful pinned reachability test explicitly produces an optimal half-integral solution with that slot integral. This is stronger than remembering which particular minimum cut the flow algorithm happened to choose.

Integer digits of any optimal half-integral solution remain simultaneously safe to fix by the [persistency argument](https://github.com/eliottcassidy2000/math/blob/30b796aa0ef31983621681ca7563aa0753f3edd3/research/witt-clock-digit-loss-lp-persistency.md). The cut and 2-SAT certificates deal with given precision measurements, not with which arithmetic comparisons actually occur or with global height.
