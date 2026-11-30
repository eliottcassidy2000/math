# E6 and E7 project to the same two shells; the Moser rotation changes the gluing

This follows the [fixed-center split](../fixed_center_fractal_hyperelliptic_20261130/)
and the [old Moser field-tower work](../../../07-reflections/hn-moser-spindle-field-tower-fta-s687.md).
Here E6 and E7 are **root lattices**, not elliptic curves.
We retain the multiplicities of their projected root directions,
then use an actual planar unit-distance construction where those
directions alone no longer suffice. This does not give a new lower
bound for the entire Hadwiger–Nelson plane.

## 1. Same planar support, different transverse counts

In the standard E8 root coordinates take E7 as the roots orthogonal
to e7+e8, and E6 as the further roots orthogonal to e6+e8.
Use the common A2 plane spanned by α=e1−e2, β=e2−e3.
For a root r let u=r·α, v=r·β. They are integers and Gram inversion
gives its squared projection length
~~~
                         (2/3)(u²+uv+v²).
~~~
Since the source norm squared is 2, the only possible Eisenstein
norms u²+uv+v² are 0,1,3 (none equals 2). The long shell is
exactly the six roots actually contained in the plane. The short
shell is a regular hexagon of squared norm 2/3; each shell has six
directions. They differ by 30 degrees and by length ratio √3.

Exact census, by enumerating integer two-coordinate and
half-integral even-sign E8 roots:
  
| Source | Collapses to zero | Short shell, total / per direction | Long shell |
|---|---:|---:|---:|
| E6 | 12 | 54 / 9 | 6 |
| E7 | 30 | 90 / 15 | 6 |

Passing from E6 to E7 leaves the entire planar support unchanged.
It adds 18 collapsed directions and six lifts at each short
direction. This is a concrete analogue of genus or fibers
growing without a visible new elliptic summand. The projection
is not a graph homomorphism on the full root graph: some root
edges collapse and the others split into two distances.
Independently, no real linear map to the plane can give every
source root one nonzero common length. Already the e_i±e_j
roots for 1≤i<j≤4 force four nonzero pairwise orthogonal
equal-length images of the e_i, by adding and subtracting their
squared norms. This is why the root-lattice chromatic phenomena
are different from planar unit-distance coloring; compare the
[actual lattice colorings](https://doi.org/10.1112/jlms.12456).

Write the planar short lattice as Λ=Z[ζ], ζ=e^(πi/3), scaling
short edges to length one. If we mark both the 1 and √3 shells
as edges, the graph has chromatic number **four**. The mod-2
classes of the two lattice coordinates give four colors; neither
shell is zero modulo 2. A K4 consists of zero and three
alternating short neighbors. But the K4 uses two distances,
so it is not a planar unit-distance obstruction. Each shell
alone is three-colorable, the long shell living in an index-three
sublattice. Even normalizing the two shells separately does not
fix the gluing: Λ and e^(πi/6)Λ have no cross-unit edges between
nonzero points. Indeed for x,y in Λ, the cross real inner
product after a 30-degree rotation lies in √3·Q. If the
distance is one it must be rational, hence zero; the sum of
two positive integral squared norms cannot be one. The union
has a three-coloring by aligning the common origin.

## 2. The entire infinite Moser gluing can be classified

Let N be a positive integer with √(4N−1) not in Q√3, and put
~~~
ρ_N=(2N−1+i√(4N−1))/(2N).
~~~
It is a unit complex number. The grids Λ and ρ_NΛ intersect
only in zero since their quotient rotation is outside Q(i√3).

**Cross-edge theorem.** Between nonzero vertices of the two
grids the cross-unit edges are exactly
~~~
                          x — ρ_N x     with |x|²=N.
~~~
In fact write a proposed contact as x and ρ_N y with x,y∈Λ.
The real part of ρ_N times the relevant product
\bar x y has a rational term and a term proportional to
√(3(4N−1)). That radical is irrational under the hypothesis.
The unit equation forces the latter coefficient to vanish,
i.e. x and y are parallel in the unrotated lattice. Write
x=kz, y=lz with z a primitive lattice vector and k,l nonzero
integers. With q=|z|² the unit equation becomes
~~~
                    q [N(k−l)²+kl] = N.
~~~
For distinct same-sign k,l the bracket is >N.
For opposite signs, putting m=|k|, n=|l|, the bracket is
N(m+n)²−mn≥(4N−1)mn>N. Thus k=l and qk²=N.
Conversely these conditions yield a unit edge by construction.

This gives the exact chromatic number of the union:
~~~
4 if the norm-N shell is nonempty and 3 divides N;
3 otherwise.
~~~
Use the usual triangular-lattice coloring m−n mod 3 for
x=m+nζ. Adjacent equilateral triangles propagate the coloring
uniquely up to permutation through the whole grid. Since
|x|²≡(m−n)² mod 3, when 3 divides N all paired shell vertices
are forced to have the color of the shared origin in any
three-coloring. For four colors, recolor one copy of that shell
with a fourth color. The shell is independent: if two shell
vertices had a unit edge, rotate the difference to 1 by a
lattice unit. Equating their norms forces real part ±1/2
at an endpoint and so 4N−1=3j², contrary to the hypothesis.
When 3 does not divide N, swap the two non-origin colors
in the second grid to satisfy all cross edges. If there are
no edges, simply align the colorings at the origin.

For N=3 this is the Moser angle, cos θ=5/6. The cross-edge
theorem says there are **exactly six** nonzero bridges in the
*whole infinite union*, not just a verified bridge in a chosen
finite drawing. Two corresponding unit diamonds through the
origin around a bridge extract the usual spindle.
This extends the repo's finite
[field escape certificate](../../../07-reflections/hn-moser-spindle-field-tower-fta-s687.md).
Its color constraints can be fed into the
[Hamiltonian closing-arc decoder](../hadwiger_pollock_closing_bits_20261129/COLOR.md)
on any finite fragment. The same branch direction can have 9
or 15 high-dimensional lifts without changing the planar
projection; the *new coupling angle*, not the number of
those lifts, creates the extra planar color. The theorem also
identifies a dead end: this entire family of two-grid gluings
never forces a fifth color.

Replay: [check.py](check.py), [receipt](receipt.txt).
