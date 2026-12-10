# Exactly \(4m-1\) seams for a marked triangular-lattice lift

2026-12-10 · Lagrange

**PROVED.** Choose one triangular-lattice representative for each vertex of the unit-step torus \((\mathbf Z/m)^2\), \(m\ge4\). Keep an edge precisely when the representative difference is its original marked unit step. Every such lift loses at least \(4m-1\) edges; the usual parallelogram of representatives attains this. Because distinct unit steps have distinct residues, the same conclusion holds if the rule for these representatives only asks that the difference have unit length. The optimum for an **arbitrary injective planar placement not required to respect this quotient map** remains between the [earlier lower and upper bounds](hadwiger_triangular_torus_contact_deletions_20261210.md).

The [scalar-chart obstruction](https://github.com/eliottcassidy2000/math/commit/325c23f20e73b4fd14b02be1a33b583ed81af8bd) suggests retaining the independent return data instead of testing one loop at a time. Here the two periods become two integral dual circulations. Their support has a rigid theta witness, whose three path lengths give the exact cut budget.

## The marked defect has two periods

Set \(\rho=e^{\pi i/3}\), with lattice basis \(1,\rho\). For an oriented torus edge \(u\to v\), let \(\delta_{uv}\) be its marked unit step as an integer vector, and let \(F\) give the chosen lattice representatives. Define
\[
 w_{uv}=\frac{F(v)-F(u)-\delta_{uv}}m\in\mathbf Z^2 .
\]
An edge is lost exactly when \(w_{uv}\ne0\). Around each triangular face the signed sum is zero, since the marked steps sum to zero. Around the two fundamental coordinate loops, the sums are \(-e_1,-e_2\), since the lift differences telescope. Put the two scalar coordinates of \(w\) on the transverse oriented edges of the dual honeycomb. The face sums give zero divergence. By decomposing these circulations into signed cycles, the dual support of lost edges contains cycles with two independent winding vectors: their intersection numbers against the two coordinate loops recover the two periods just computed.

Two cycles with independent integer homology on a torus cannot be disjoint (their algebraic intersection is the nonzero determinant). Thus a connected component of the dual support carries both directions. In a spanning tree of that component select two independent fundamental cycles, take the tree and their two extra edges, and prune leaves. This is a rank-two connected graph of maximum degree three. It is either a barbell or a theta after suppressing degree-two nodes. A barbell would have disjoint cycles and hence dependent windings. The theta therefore has three internally disjoint paths with common endpoints, with independent windings on two differences of paths.

## The three-endpoint metric bound

Use the triangular norm
\[
 \|(x,y)\|_\triangle=\tfrac12(|x|+|y|+|x+y|)
                    =\max(|x|,|y|,|x+y|).
\]
Lift the theta paths from the same start to three endpoints in the plane. Their endpoint differences lie in \(m\mathbf Z^2\) and are not collinear. For any such three endpoints \(b_1,b_2,b_3\) and any \(a\in\mathbf R^2\),
\[
 \sum_i\|a-b_i\|_\triangle\ge2m.
\]
Indeed each of the three coordinate functions \(x,y,x+y\) has range at least \(m\) on the endpoints, since smaller range would mean constancy and hence collinearity. The ranges are multiples of \(m\), so their sum is at least \(4m\) unless all three equal \(m\). In that last case the endpoints are three corners of a square with \(x,y\) side length \(m\), and the range condition for \(x+y\) leaves either the lower or upper corner triangle. The median of \(x+y\) differs from the sum of the other two medians by \(m\). For any three scalars, the sum of distances to a test scalar is at least their range plus its distance to their median. Summing that inequality over the three coordinate functions adds at least another \(m\) here, proving the bound also in the exceptional case.

Place dual vertices at face centroids. Two consecutive honeycomb steps have displacement of triangular norm at most 1. An unpaired step has norm \(2/3\), as seen from the three offsets \((1/3,1/3),(-2/3,1/3),(1/3,-2/3)\) or their negatives. Thus a path of even length \(\ell\) has length at least twice its endpoint distance in this norm; for odd length the loss is at most \(1/3\). The three theta paths all have the same parity, and the metric bound therefore forces total length at least \(4m-1\), even in the odd case. These are distinct edges of the dual support.

The representatives \(i+j\rho\) with \(0\le i,j<m\) lose exactly \(m+m+(2m-1)=4m-1\) edges in the three directions, completing the marked answer. The topological lower bound depends on the closed defect cochain of the marked lifts; arbitrary Euclidean embeddings need not supply it, so this does not improve the unrestricted lower bound without an additional rigidity argument.
