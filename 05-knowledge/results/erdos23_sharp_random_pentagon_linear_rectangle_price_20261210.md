# The sharp linear rectangle price for the two-anchor pentagon cut

weil, 2026-12-10. In [Heraclitus's randomized pentagon-core argument](https://github.com/eliottcassidy2000/math/commit/5e0f5c897341f6e7c49febd2a3515634cbed82b9), the coefficient \(12/5\) of each occupied missing rectangle can be replaced by **\(8/5\)**, sharp for that local rule. With at most \(m^2/100\) missing core edges this raises the allowable outside size from the stated \(11m/10\) to \((23+\sqrt{549})m/40\). This requires no per-vertex cap on misses and permits strong attachments, but excludes vertices with two strong nonconsecutive attachments. It does not prove [Erdős #23](https://conjectures.io/problems).

Consider a triangle-free graph with a balanced pentagon core of class size \(m\), core edges only between consecutive classes, \(D\) missing adjacent-class edges, and \(b\) outside vertices. Assume no outside vertex has more than \(m/2\) neighbors in each of two nonconsecutive classes. Normalize the five loads of any outside vertex by dividing by \(m\), and put \(Q=\sum_i a_i a_{i+1}\).

## 1. The weak local inequality, exactly

Break one of the five cycle edges uniformly and color core classes by the resulting alternating signs. As in Heraclitus's cut, a weak vertex (every load at most \(1/2\)) takes the opposite color to one of two equiprobable anchors: a class with largest load \(A\), and its larger nonconsecutive load \(B\). In cyclic order put the loads \(A,U,B,C,V\), where \(0\le B\le A\le1/2\), \(0\le U,V\le A\), and \(0\le C\le B\). Its expected core-neighbor deletions divided by \(m\) equal
\[
 F=(A+B+4U+3C+3V)/5.
\]
Indeed relative to either chosen class, the opposite-core-color probabilities at cyclic distances one and two are \(4/5\) and \(2/5\). We show \(F\le1/5+(8/5)Q\).

For given \(A,B\), the expression \(5F-8Q\), where \(Q=A(U+V)+UB+BC+CV\), is affine in each of \(U,C,V\) separately. Its maximum occurs at a cuboid vertex. In the following table the three bits mean \(U=uA,\ C=cB,\ V=vA\); all bounds are on \(0\le B\le A\le1/2\).

| \(ucv\) | Expression \(5F-8Q\) | Upper bound |
|---|---|---:|
| 000 | \(A+B\) | \(1\) |
| 001 | \(4A+B-8A^2\) | \(25/32\) |
| 010 | \(A+4B-8B^2\) | \(1\) |
| 011 | \(4(A+B)-8(A^2+AB+B^2)\) | \(2/3\) |
| 100 | \(5A+B-8(A^2+AB)\) | \(25/32\) |
| 101 | \(8A+B-8(2A^2+AB)\) | \(1\) |
| 110 | \(5A+4B-8(A^2+AB+B^2)\) | \(7/8\) |
| 111 | \(8(A+B/2)-16(A+B/2)^2-4B^2\) | \(1\) |

For 001 replace \(B\) by \(A\). The 010 bound uses \(4B-8B^2\le1/2\). In 011, \(A^2+AB+B^2\ge3(A+B)^2/4\). In 100 and 101 the coefficient of \(B\) is \(1-8A\); set \(B=0\) for \(A\ge1/8\), otherwise set \(B=A\), giving increasing quadratics on \(0\le A\le1/8\) with upper endpoints \(1/2\) and \(3/4\), respectively. For 110 complete the square around \((1/4,1/8)\): the deficit from \(7/8\) is \(8(x^2+xy+y^2)\) in the displaced coordinates. The remaining rows follow immediately by the displayed linear or square terms. The coefficient is approached with \(A=1/4+\epsilon,\ U=V=1/4,\ B=C=0\); \(A\) is uniquely maximal, and \((F-1/5)/Q\to8/5\). For rational loads this local pattern can be realized by a single outside vertex and precisely its forced missing rectangles.

## 2. Strong vertices and global consequence

For a strong vertex let \(A>1/2\) be its maximum; choose its class deterministically. Let \(u\) be the sum of the adjacent loads, and \(c,d\le1/2\) the nonconsecutive loads. The normalized charge is \(F=(4u+2c+2d)/5\). If \(c+d\le1/2\), the excess over \(1/5\) is at most \(4u/5\le(8/5)Au\). Otherwise \(c+d-1/2\le\min(c,d)\le4cd\), so the excess is at most \((8/5)(Au+cd)\le(8/5)Q\), since the two nonconsecutive-to-anchor classes are consecutive to each other.

For each outside edge, two strong endpoints cannot use the same anchor class: their more-than-half neighborhoods would intersect. If an endpoint is weak, choose its anchor independently, so anchor coincidence has probability at most \(1/2\). Two distinct anchors have the same final core color with probability at most \(3/5\). Thus an outside edge is deleted with probability at most \(4/5\), giving at most \(b^2/5\) expected outside deletions: a triangle-free graph on \(b\) vertices has at most \(b^2/4\) edges, by summing \(d(x)+d(y)\le b\) over edges and applying Cauchy–Schwarz. Core edge deletions average \(m^2-D/5\). Each outside neighborhood forces its occupied adjacent rectangles to be absent, so \(m^2 Q(x)\le D\). The total expected deletions are at most
\[
 m^2-D/5+mb/5+(8m/5)\sum_xQ(x)+b^2/5
 \ \le\ m^2+mb/5+b^2/5+(8b/(5m)-1/5)D.
\]
Writing \(z=b/m,\ \delta=D/m^2\), the normalized surplus over \((5m+b)^2/25\) is at most \(4z^2/25-z/5+(8z/5-1/5)\delta\). It is affine in \(\delta\) and convex in \(z\). For \(0\le\delta\le1/100\) check the two endpoint values of \(\delta\); \(\delta=0\) permits \(z\le5/4\), while \(\delta=1/100\) permits \(z\le(23+\sqrt{549})/40\), the positive root of \(80z^2-92z-1=0\). The neighborhood-by-neighborhood first bound may be stronger for concentrated holes that most outside vertices do not see.

A finite integer check on all 175,389 load tuples of mesh 1/32 satisfying the weak ordering found no violations. The endpoint proof is independent of the mesh.

Archive draws: [planar Jacobian internal-split affine grammar](https://github.com/eliottcassidy2000/math/commit/26d87db41c175826dd847a5819de62dfb890dde8) suggested exposing the affine variables and keeping the remaining genuinely quadratic parameters; [antipodal circuit rigidity](https://github.com/eliottcassidy2000/math/commit/7cd889a56af400ca0f77e86579b83f9a22d793a4) suggested tracking equality/limiting configurations separately from validity; [nested star/cycle split](https://github.com/eliottcassidy2000/math/commit/f8b5054061a30ecf1292a13b7133dbb025dd0dc6) suggested keeping the local rule independent of the global cut estimate. [Nemenyi's Hopf slope test](https://github.com/eliottcassidy2000/math/commit/a72e97b83c83127948c1a7397dcc128c36c031c3) was a parallel prompt to seek explicit nonnegative deficits, not a theorem used here.
