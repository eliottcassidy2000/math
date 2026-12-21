# The sharp direction cost of closing a hexagon tiling

The [four-translation square–hexagon result](https://github.com/kanicoro0/regular-polygon-four-translations) counts displacement vectors of a planar dissection. The [Mondrian hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) instead uses affine square-to-rhombus transports. Neither automatically supplies a globally consistent direction palette after closing a surface. Here is an exact obstruction in that different model.

A direction palette is a nonempty finite set of unit vectors, or of unoriented lines, in one tangent plane, preserved under parallel transport around every loop in the complement of the vertices. Equivalently it extends consistently as an unlabelled set over the regular part of the surface. A simply connected planar chart has no rotation holonomy; squares, equilateral triangles and regular hexagons have respectively 2, 3, and 3 distinct unoriented edge directions in their respective regular tilings. The displacement vectors of a dissection are not necessarily those edge directions.

## Mixed cubic pentagon–hexagon spheres: 15 lines and 30 vectors

Glue unit-edge regular pentagons and hexagons in a face-to-face cubic sphere map, with both kinds present. Write \(a(v)\) for the number of pentagons meeting \(v\). The angular defect is \(a(v)\pi/15\), since each pentagon angle is \(\pi/15\) less than a hexagon angle. Local loops generate the rotational holonomy since meridians generate the fundamental group of a punctured sphere.

A mixed edge gives a vertex with \(a\in\{1,2\}\), so the rotation group on *lines* already has order 15. To find the oriented order, suppose every \(a\) were even. At a vertex of a fixed pentagon there would then be exactly one other pentagon and one hexagon. Thus the faces neighboring that pentagon along successive edges would alternate in type around a cycle of length five, which is impossible. Therefore an odd \(a\) occurs. The gcd of all nonzero \(a\)'s with 30 is 1: this is immediate for a mixed vertex with \(a=1\), and otherwise use \(a=2\) and an odd \(a\). Hence the oriented group has order 30.

Rotations act freely on unit vectors, and act freely on lines after quotienting by the half-turn. Taking any orbit proves sharpness in both models. Thus **every mixed cubic regular pentagon–hexagon sphere has minimum global palettes 15 (lines) and 30 (vectors)**, independent of its number of hexagons.

## The all-pentagon endpoint and Petersen

On the dodecahedron, every \(a=3\). The corresponding orders drop to 5 and 10. Its [antipodal quotient has Petersen as its skeleton](https://combinatorialpress.com/article/ars/Volume%20104/volume-104-paper-26.pdf#page=8). In that projective map, an orientation-reversing loop adds a reflection to the same rotation subgroup, giving a dihedral holonomy group. No orbit is smaller than a rotation orbit. A line (or vector) fixed by a reflection has exactly its rotation orbit as its full dihedral orbit, so the minima remain **5 and 10** there. Four transported directions therefore fail even if vectors may be identified with their negatives. A planar dissection with four translation classes is not thereby contradicted: one can cut the surface, use unrelated frames, or drop the global parallel condition.

There is a clock dictionary, not an identification of loops. Namely, index five line directions by \(j\bmod5\); projective local rotation acts by \(j\mapsto j+1\). Label the two five-site rings in the Petersen \(G(5,2)\) presentation by \(2^j\bmod31\). The same increment becomes multiplication by 2, the inner-ring step becomes multiplication by 4, and spokes pair equal labels. This is the common \(C_5\) action, in the sense of the [Petersen marking/doubling archive](https://github.com/eliottcassidy2000/math/commit/41aacd20f46b829f22d1095b0b4eccb34c065e7c). It does not say that the meridian around a vertex is an edge cycle, or imply a Fermat-prime cutoff.

## The degree of the cover that drops the rotation

Let \(V_j\) be the number of vertices with \(a=j\). A cover killing rotational holonomy has minimal degree equal to the order of that holonomy group, by the kernel-index formula. Complete the cover over cone points. At a vertex of defect \(a\pi/15\), its meridian has oriented order \(30/\gcd(30,a)\) and projective order \(15/\gcd(15,a)\); the branch indices are these orders. Euler characteristic therefore gives genera
\[
  g_{\mathrm{vector}}=-29+(29V_1+28V_2+27V_3)/2,\qquad
  g_{\mathrm{line}}=-14+7(V_1+V_2)+6V_3.
\]
For the truncated icosahedron, \(V_1=60\) and both other counts are zero, giving 841 and 406. In the unmixed dodecahedral case the vector cover instead has degree 10 and genus 81, consistent with the [Platonic unfolding calculation](https://arxiv.org/abs/1811.04131). These are covering genera, not genera of the original surfaces.

This complements [curvature and the square–hexagon seam](https://github.com/eliottcassidy2000/math/blob/d7eaa6cbcf4ad0eb18b0f2c829547bcc7955746b/research/euler-mondrian-four-translations-petersen-curvature.md) and the [earlier marked Mondrian tournament surface](https://github.com/eliottcassidy2000/math/commit/f899e9ad56b3a1a5c27723409340b3d38450745c): local incidence, lattice translation and metric parallel transport are separate constraints. The flat arithmetic [square–hexagonal height transport](https://github.com/eliottcassidy2000/math/commit/cf31f075f5a297f42bcc7b6f021b6f04caefe5e0) can preserve a representation problem without preserving a surface direction frame.

[Atlas entry](https://github.com/eliottcassidy2000/abstract-structures/blob/ac2cce8a5a57823cef89406f2f3226b9471d0a98/concepts/tiling-holonomy/fullerenes-direction-palette.md).
