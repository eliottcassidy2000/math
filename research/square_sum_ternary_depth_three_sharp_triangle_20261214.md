# Ternary depth is a genuine third color: a center-135 triangle

For fixed positive odd C with \(v_3(C)=2a+1\), the full physical square-sum port conflict graph is properly colored by the \(a+2\) values
$$x\longmapsto \min(v_3(x),a+1).$$
Thus at \(v_3(C)=3\) the graph is 3-colorable, improving the information in [the single ternary binary cut](https://github.com/eliottcassidy2000/math/blob/29b367d793ff8b9d6d9a7396b7f5a99e0bb55964/research/square_sum_physical_ternary_cuts_beyond_radial_half_20261214.md). This three-color upper bound is sometimes required: center **135** has a triangle of port roots **45,61,93**, one in each color. The same holds at \(C=135s^2\) with \(\gcd(s,6)=1\) (or any odd s with \(3\nmid s\)), by scaling the roots and witnesses by s.

To prove the coloring, if both roots have the same finite valuation j≤a, divide the equation \(x^2+y^2-z^2=2C\) by \(3^{2j}\) (3^j divides the witness z). Both resulting roots are units and the scaled center is divisible by 3, giving \(z'^2\equiv2\bmod3\), impossible. If both roots are in the final class \(v_3\ge a+1\), the same divisibility would require \(3^{2a+2}\mid C\), also impossible.

For C=135 the labels of the three ports are 1890, 3586, 8514. The three port sums are
$$
1890+3586=74^2,\qquad
1890+8514=102^2,\qquad
3586+8514=110^2.
$$
All labels are positive, distinct, and different from the center. The root valuations are 2,0,1, so this witnesses each distinct pair of colors on the same physical graph. In particular an alternating valuation-parity color would miss the edge between levels 0 and 2. This is a chromatic witness, not a matching or independence density bound; the existence of triangles at center 27 and the sharp chromatic number at higher depth are not decided here.
