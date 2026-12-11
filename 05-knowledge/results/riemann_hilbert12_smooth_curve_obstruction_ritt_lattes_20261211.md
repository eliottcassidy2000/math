# Geometric Hilbert 12: proper rational curves also fall into the finite CM cap

**PROVED**, using Ritt's theorem and the
[finite-composite CM field obstruction](riemann_hilbert12_proper_genus_one_cm_caps_20261211.md).
Let K be neither Q nor an imaginary quadratic field. No finite-type
flat separated Λ-model over O_K whose geometric generic fiber is a
finite disjoint union of smooth curves and points can generate all
of K^ab by its ray-periodic points. This includes proper and affine
components of all genera, and includes nonsplit original components.
It does not cover singular curves or higher-dimensional components.

The new case is a proper genus-zero component. The
[affine result](hilbert12_lambda_smooth_affine_curve_obstruction_20261211.md)
and the
[proper positive-genus result](riemann_hilbert12_proper_genus_one_cm_caps_20261211.md)
give the remaining cases. The essential distinction is that proper
rational maps can be Lattès maps; ruling out only power and
Chebyshev maps would leave the classical CM construction unaccounted for.

## 1. Two actual prime-degree lifts on the same component

Choose one finite Galois splitting field F for the finitely many
components and identify the genus-zero component over it with P¹.
Spread the smooth proper components (and the coordinate) at good
places. At any rational prime p completely split in F, the
reduction of the chosen prime-ideal Frobenius lift preserves each
component. The generic morphism therefore does too. The degree
is **exactly p**: pull back a positive-degree line bundle and
compare degrees in the smooth proper family. In particular there
is no reliance on preservation of the degree of a rational-function
formula after reduction.

Take two different such primes, with commuting restrictions f
and g of prime degrees p and q. They have no common positive
iterate because p^a cannot equal q^b. By Ritt's commuting rational
function theorem, in the form reviewed and used by
[Pakovich](https://arxiv.org/abs/1604.04771), f is conjugate to a
power z↦z^(±p), to a signed Chebyshev polynomial, or is a Lattès
map. The conjugacy in the first two cases can be taken over a
finite extension: it solves a finite algebraic system over the
splitting field.

There is no need to classify the centralizer or to put all prime
lifts into the same normal form. If x is fixed by an iterate h^k
of **any** higher-degree good split lift h, the f-orbit of x lies
entirely in Fix(h^k) by commutation. This is a finite set.
Ray-periodicity gives such h by choosing a good split prime
outside the conductor as in
[Borger–de Smit, section 8](https://arxiv.org/pdf/1809.02295).
Thus every ray-periodic point is preperiodic for the one chosen f,
even at conductors divisible by p. This is a global finiteness
argument, not a statement about individual crystalline Hodge lines.

## 2. All three special maps are covered

* **Power.** Preperiodic points are 0, infinity and roots of unity:
  for a nonzero finite preperiodic value two distinct signed powers
  of it agree.
* **Chebyshev.** The finite map z↦z+z^-1 semiconjugates a signed
  power on G_m to the signed Chebyshev map, after normalization.
  A lift of a finite preperiodic point has finite orbit because the
  fibers are finite, so it is torsion in G_m. Infinity adds no field.
* **Lattès.** Use a finite elliptic cover π:E→P¹ and an affine
  endomorphism h(P)=αP+b with πh=fπ. Since deg(h)=deg(f)=p, the
  endomorphism α is not multiplication by an integer. Thus E has
  complex multiplication by some imaginary quadratic field M.
  These data can be chosen algebraic: the existence of a
  commutative diagram with a smooth Weierstrass curve, a nonconstant
  map of the chosen cover degree, and a self-map of degree p is
  given by finitely many polynomial equations and nonvanishing
  conditions. One can represent the finitely many coordinates of
  the maps by rational expressions of the degrees in any one
  complex solution, clear denominators and impose the nondegeneracy
  conditions. A complex point of that finite-type algebraic system
  over the algebraic closure then gives a point over the algebraic
  closure itself. Include the resulting finite data in F. Translate
  the elliptic origin to a fixed point of h, which exists because
  α−1 is an isogeny. A lift of an f-preperiodic point has finite
  orbit under α by finiteness of the cover; that implies torsion,
  as α^a−α^b is a nonzero isogeny for a>b. Thus all the points in
  question are images of torsion on this one CM curve.

The normalization changes, elliptic cover data and translations
are chosen once per component, not once per conductor. The first
two cases are contained in a fixed finite enlargement of Q^ab;
the last is contained in F M^ab by the
[fixed Weber marks argument](riemann_hilbert12_proper_genus_one_cm_caps_20261211.md).
A finite union of components therefore gives only a finite
composite of these caps. The split-inertia criterion in that
note says the composite can contain K^ab only when K=Q or K is
one of the imaginary quadratic CM fields actually used.

In particular a collection of curves, even mixing affine models
with actual CM torsors and Lattès quotients of different CM types,
cannot solve the geometric Hilbert 12 problem over a higher-degree
base or a real quadratic field. The obstruction is to this
dimension-one smooth family; it is not an obstruction to arbitrary
absolute shtukas or arbitrary higher-dimensional Λ-models.
