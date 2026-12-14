# Exact triangle certificate at a source in the parity cut class

Use the [parity spectral classification](https://github.com/eliottcassidy2000/math/commit/5024242baad042d8c187ed98c21d3781ab10234a) and the [anchored trace/path theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/eb3d51aa0800bc0c31a0fe58003636b401962133). In a known cut-switching class, choose a reference tournament with distinguished vertex 0 a source. Such a reference always exists by switching precisely the current in-neighbors of 0. Read actual anchored triangle **cyclicity**, not black-box comparisons. When all answers are zero, the exact certificate cost for the entire labeled induced path polynomial is
    n−2 + number of nontrivial SCCs of T−0,    for n≥2.
It holds for both adaptive and nonadaptive probes on this transcript. At n=4k in the constant-parity mod-two spectral stratum, the worst such cost is exactly n−2+k.

## Convert the anchored flags into implications

Write x_0=0 and let x_i indicate the unknown cut from the source reference. For an arc i→j in its core, the switched triangle {0,i,j} is cyclic iff (x_i,x_j)=(1,0), by examining its three arcs. Thus a zero answer at that pair says x_i≤x_j. All zero probes force all anchored flags to vanish exactly when their arc graph has the same reachability as the core. Necessity: if a missing implication i→j is not supported by a path of probed arcs, set x=1 precisely on the vertices reachable from i in the probed graph. The resulting tournament still meets every probed condition but now has a cyclic triangle {0,i,j}: its induced path count is three instead of one. Sufficiency follows by composing the implications. With all flags zero the trace parities and flags determine the original anchored traces and hence every induced count.

## Retain reachability with the minimum number of arcs

Within a nontrivial strong component of size s, at least s arcs must be retained, as every vertex needs an outgoing arc within that component. A strong tournament has a directed spanning cycle, so s suffice. For completeness, a longest directed cycle is spanning: any outside site having both types of contact can be inserted at a change of contact along the cycle. Otherwise outsiders uniformly dominate or are dominated by it. Strong connectivity then supplies an arc from the dominated set to the dominating set, and that pair can be inserted along any cycle arc, a contradiction. The condensation of the core is a linear order, so one arc between each consecutive pair of components is necessary and enough. For m components of which r are nontrivial, the cost is (n−1−(m−r))+(m−1)=n−2+r.

## The constant-parity extremum

The source has odd outdegree at n=4k, so all core outdegrees have odd parity. Every SCC of size three is a directed triangle and has internal outdegree one, so the number of vertices in components later than it must be even. Between consecutive size-three SCCs there must therefore be at least one odd-sized SCC. If t is the number of size-three components, h the number of larger odd-size nontrivial components, and s the number of singletons, then t−1≤h+s. The n−1 core vertices number at least 3t+4(r−t)+h+s≥4r−1. Thus r≤k. Conversely the core arranged as k directed triangles separated by k−1 singletons has all outdegrees odd: reading from the right, a triangle sits above an even suffix and a singleton sits above an odd suffix. Adding the source attains r=k.

This budget is for a geometric, output-specific certificate of the zero transcript, not the worst adaptive complexity of arbitrary patterned positive flags. It lets an adaptive chart spend no bits on comparing paths inside a component when a minimal implication cycle already certifies agreement.
