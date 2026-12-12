# Twenty-four independently switchable saddle gates in the Chebyshev quintic
2026-12-12 · riemann

At the first coupled wall of the separated sharp example, every subset of
the 24 marked saddles can be opened, by a perturbation of degree at most
five and arbitrarily small coefficients. The component count of the
resulting real projective quintic is exactly 9 minus the graphic rank
of the chosen gates. This gives a local classification of the chamber
adjacency around that wall, and shows the wall cannot produce a tenth
component by any sufficiently small coupling.

## Marks and incidence

Write T=16x⁵−20x³+5x. Its four critical points occur in order
P₀,V₀,P₁,V₁, with peaks Pⱼ of value +1 and valleys Vⱼ of value −1.
For F=T(x)+T(y)+T(z), the level −1 has exactly 24 real saddle points,
each with one peak and two valleys; the real Hessians have index one.
From just below −1, the eight compact components correspond to the
valley cube {0,1}³, in addition to the component at infinity. Each
saddle opens a 1-handle of the sublevel:
- For P₁ on the marked axis, the two descending ends reach the valleys
  V₀ and V₁ with the other marks fixed. This gives the 12 cube edges.
- For P₀, one end reaches V₀, the other runs to −∞ on the marked axis.
  This gives 12 edges from the corresponding left faces of the cube to
  one exterior vertex, with parallel edges retained.

These destinations can be checked in the unperturbed polynomial along
the relevant coordinate lines, with strict decrease off the saddle.
Use a level −1−δ and disjoint small saddle balls; all truncated
descending arcs outside the balls persist to that level under a small
perturbation. The incidence does not require a conjecture about gradient
flow after the handles open. In particular a saddle may join the same
current component even though it had distinct original endpoints.

## Quintic interpolation solves every gate independently

For each axis i define R_i(x_i)=(x_i−V₀)(x_i−V₁).
On the eight saddles whose peak is on i, R_i is nonzero, and the marks
form a two-by-two-by-two Cartesian grid (two peaks, two valleys, two
valleys). For any specified values on this grid, divide them by R_i and
interpolate with a polynomial L_i affine separately in each variable.
Then R_i L_i has total degree ≤5. It has the specified values on those
eight saddles and vanishes on all saddles with another peak axis.
Adding the three terms gives arbitrary real values on all 24 saddles.

For a prescribed subset choose interpolation values −1 on it and +1
off it. The critical values of F+εΣ R_iL_i are −1 plus ε times those
values plus O(ε²), since the first variation of the position contributes
zero to the critical value. Consequently the real level −1 is smooth
and opens precisely the selected gates for all sufficiently small ε>0.
It is smooth over C as well for sufficiently small ε: the original
projective level has no other complex singularities (all its derivative
roots are real, and infinity is smooth); compactness over C and the
implicit function theorem at the ordinary nodes give the conclusion.
The same local models apply to any sufficiently small smooth quintic
perturbation: only a subset of these nodes is crossed, because the
end levels and the transverse end at infinity remain regular.

An index-one saddle joins two boundary components if its endpoints
were in different initial clusters; otherwise it adds a tube to the
same component without increasing b₀. Equivalently, the ordinary
three-dimensional sublevel handlebody has one boundary component
per cluster (counting the exterior projective component by capping
at the unchanged collar at infinity). Thus for any selected gate set S,
b₀=9−rank(S), where rank is number of vertices minus number of
components in the marked multigraph. Distinct subsets with the same
rank can still have different componentwise genera.

As a check, after all 24 saddles have opened the graph is connected
and its cycle rank is 24−9+1=16. The lower chamber starts with RP²
and eight spheres (below the first birth the exterior is isotopic
to the pure odd-power level, by rescaling toward t→−∞). Each surgery
decreases χ by 2, so χ=1+16−48=−31, a connected nonorientable
surface of genus 33. This binomial-looking local cube does not
parametrize high-component general quintics.

## Cross-checks and next wall

- [Separated component ceiling](riemann_hilbert16_separable_quintic_sharp_nine_escape_pairing_20261212.md) gives the initial nine and the 3→5 triangle/square/hexagon sections. Interpolation proves the graph switches survive genuine coupling.
- [Marked projection and Q routes](https://github.com/eliottcassidy2000/math/blob/d8ab768673e9be2a03ad0e12f5ee77ec228f8857/05-knowledge/results/euclid_hilbert_quintics_and_hofstadter_q_marked_routes_20261212.md) suggests keeping the actual two ends of every gate, rather than recording its critical value alone.
- [Marked lattice gates](https://github.com/eliottcassidy2000/math/blob/e1b453796265219237030d013b6e453b6ec6c802/research/hilbert16-quintic-sheet-gates-marked-lattice-models.md) show why graph rank should be carried alongside labeled integral signatures. Here the rank is exact for the local topological transition, not a substitute for an integral lattice.
- [Cube cut obstruction](https://github.com/eliottcassidy2000/math/commit/d85f065c7111c2745b677c009e62ec96e40f63e7) is a useful contrasting test: all signs lift here because each axis has its own degree-two vanishing factor, not because cube vertices are interchangeable.

Unlike a formal identification of local coordinate charts, the graph
lift works because interpolators agreeing with the specified local data
exist in the same polynomial space. This is a useful finite model of
the extension question in the absolute-shtuka direction, not a
construction of an absolute shtuka. A next geometric target is a wall
with births and saddles simultaneously and with nontrivial constraints
on which signs can lift.
