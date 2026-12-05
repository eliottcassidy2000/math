# Unit distances before and after metagraph compression

Use the [physical-line convention](https://github.com/eliottcassidy2000/math/commit/41f16cbeb2be2100bd6a1aeac81815919773a395): fix an ascending Hamiltonian spine, let \(m=\binom{n-1}{2}\) be its number of free chords, \(\phi\) complement those bits, and \(\tau\) reflect chord positions. A blue line has pointwise fixed endpoints under \(\tau\); a black line is not pointwise fixed. The outer chord is a fixed position, so no reflection exchanges the two endpoints of a line.

## Physical lines: equal lengths, unequal directions

For \(n\ge3\) send a tiling \(t\) to \(x_t=(-1)^t/(2\sqrt m)\) coordinatewise in \(\mathbb R^m\). Then
\[
\|x_t-x_u\|^2=d_{\rm Hamming}(t,u)/m .
\]
Thus the **unit edges are exactly the physical blue and black lines**, all as antipodal diameters. The reflection permutes axes orthogonally. If \(a\) reflected chord pairs disagree, the squared component of the unit displacement in the antisymmetric subspace is \(2a/m\): in one mismatching pair the two sign coordinates are opposite and both of squared magnitude \(1/m\). Blue is exactly zero perpendicular component; black is positive. Global \(a\) is binomial \(\mathrm{Bin}(r,1/2)\) with \(r\) the number of reflected chord pairs. At an individual self-converse class the mean squared perpendicular component is \(2/m\) times the trace of the covariance of the marked difference vector. A one-dimensional readout instead samples only one quadratic projection of it.

In particular the earlier 17-path classes of canonical masks 16 and 83 have the same 5 blue and 12 black incidences but different perpendicular energies, \(2/5\) and \(24/85\). The sums of per-mark covariance numerators are 34 and 24 respectively (four reflected pairs); divide by 17 and multiply by \(2/10\). This puts the [left-bend variance](https://github.com/eliottcassidy2000/math/commit/41f16cbeb2be2100bd6a1aeac81815919773a395) on an actual unit segment, without changing its length.

Without the Hamming metric, the physical graph is only a matching and can readily be realized on a circle of radius \(1/2\), assigning each line a separate antipodal pair. If one requires a common midpoint for all unit lines **and an orthogonal reflection realizing the actual \(\tau\)**, three dimensions are necessary and sufficient as soon as there are at least two blue lines and at least one black orbit (as for \(n\ge4\)). In the plane the fixed locus of a nontrivial orthogonal reflection is a line, which has only one antipodal pair at radius \(1/2\). In three dimensions use the fixed equatorial plane for the blue lines; assign each two-line black orbit a generic orbit under equatorial reflection and central inversion. Distinct generic assignments avoid every unintended coincidence, and only antipodes have unit distance. If the common midpoint condition is dropped, widely separated planar blue segments on the reflection axis and reflected black segments off it suffice.

## Quotient lines: large cliques and ambiguous lengths

Putting one point at each unlabelled class contracts every intraclass line to a loop, already impossible at unit length. Dropping loops and merging parallels does not fix the problem. Exact sequential clique computations on the simple supports give:
\[
\begin{array}{r|rrrrr}
n&3&4&5&6&7\\
\omega&2&2&5&7&13\\
\text{blue loops}&0&1&0&2&0\\
\text{black loops}&0&0&4&6&44\\
\text{distinct pairs carrying both colors}&0&0&0&4&50
\end{array}
\]
Maximum-clique witnesses at 5,6,7 in increasing canonical mask order are respectively
\[
(4,8,10,12,41),\quad (24,89,146,148,177,282,345),
\]
\[
(1592,5682,9336,9400,9521,9522,9524,9528,9585,9649,9784,11384,22066).
\]
These are for the unoriented support, not the [direction-consistent section](https://github.com/eliottcassidy2000/math/commit/1892c70ae6b707291b38acef0c8803faca9ad923). The seven-vertex clique requires at least 12 Euclidean dimensions if every interclass edge is to have unit length at its class point. This is a lower bound, not an exact dimension of the full quotient.

At order six the very same class pair 16/83 carries both blue and black lines: in lexicographic free-chord order and with outer chord bit zero, tiling mask 502 gives a blue witness and mask 119 a black witness, each joined to its bit complement. Thus not even an arbitrarily high-dimensional point-per-class model can give distinct scalar lengths to the two colors. Direction or incidence labels are essential.

Replay convention: encode the full tournament by lexicographic unordered arc bits, bit 1 for the increasing arc, and canonicalize by minimum over vertex permutations. Enumerate every fixed-spine chord mask. For each newly seen tiling canonically relabel its tournament and identify its orbit of spine tilings by enumerating Hamiltonian permutations. Iterate all complement lines once using outer chord bit zero. To search the simple-support clique number, branch over one candidate vertex, keeping only later candidates adjacent to it and pruning when current size plus candidate count cannot beat the recorded maximum. The sizes are finite exact, not a growth law.

## A quantitative planar obstruction even if fibers are split

Discard loops for this test. Suppose physical copies of a class can be placed separately, but within radius \(\eta\) of a center assigned to their class. If every physical interclass line is length one, centers belonging to a \(K_q\) lie at distances in \([1-2\eta,1+2\eta]\), by the triangle inequality. For \(q\) planar centers of minimum separation \(d>0\) and diameter \(D\), the disjoint interiors of the radius-\(d/2\) disks have area \(q\pi d^2/4\), and their union has diameter at most \(D+d\). The [isodiametric inequality](https://users.renyi.hu/~carlos/Brunn-Minkowski-Book-2024-02-05.pdf) gives \(D/d\ge\sqrt q-1\). In the seven-vertex quotient this yields
\[
\eta\ge\frac12-\frac1{\sqrt{13}}=0.2226499\ldots
\]
even after disregarding every loop. Retaining a loop forces radius at least \(1/2\) trivially.

At order five the golden bound is stronger than the area bound: any five planar centers obey \(D/d\ge\varphi\). If all are the vertices of a convex pentagon, one interior angle is at least \(108^\circ\); applying the cosine law to its two adjacent edges gives an opposite chord at least \(2d\sin54^\circ=\varphi d\), since the two lengths are at least \(d\) and cosine is negative. Otherwise some center lies in a triangle on other centers, so two directions from it to triangle vertices have angle at least \(120^\circ\) and give \(D\ge\sqrt3d\); a point on a line segment gives the stronger bound \(2d\). The regular pentagon attains the center ratio, though this gives no claimed sharpness for the full metagraph fiber problem. The resulting compression radius is at least \((\sqrt5-2)/2\). Thus the golden ratio appears here by planar geometry, separately from the [golden phase return optimum](https://github.com/eliottcassidy2000/math/commit/db4737de5f78e5a060896a859b2eec4ff466b359).
