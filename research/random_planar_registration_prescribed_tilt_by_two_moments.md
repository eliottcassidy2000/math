# Choose a prescribed planar staircase shape with two mixed moments

The [uniform random two-shore repair](https://github.com/eliottcassidy2000/math/blob/f8656d552c0e308ec05b0ec28ef9ca18db222b71/05-knowledge/results/random_two_path_registration_sharp_planar_retention.md) has near-optimal retention \(4\sqrt n\) and [uniform boundary mass](https://github.com/eliottcassidy2000/abstract-structures/commit/7c2f4cb37d6754b6a45513ec30f055b97a5cee87) on a fitted tilted rectangle. Every rectangle parameter \(t\in[0,1]\) can attain this leading count, and a simple secondary score can choose its parameter.

For an interior \(t\), its corners are \((0,t),(1-t,1),(1,1-t),(t,0)\). Trim the sides near corners and place small disjoint squares with diagonals along the trimmed sides. Use positive gaps but make their total horizontal span approach that of the four sides. Take a longest chain of the matching slope in each square. The chains concatenate along each side, and the outward quadrant of each selected point stays empty, since separate trimmed sides stay away from each other's forbidden quadrants by a positive margin in at least one coordinate. The margin is uniform on trimmed compact sides; where one coordinate comparison holds with equality, the other comparison is strictly safe. The ordinary rectangle chain law gives \(2\sqrt n\) per unit horizontal span and supplies uniform mass along the slope-\(\pm1\) sides as the mesh shrinks. The total horizontal span is \(2\). A fixed succession of finer meshes and then a diagonal limit yields \( (4-o(1))\sqrt n\) retained with normalized boundary mass on the prescribed rectangle. Degenerate endpoints follow by interior approximation.

For target \(u\in[0,1]\), use secondary point score \(f_u(x,y)=2u|x-y|-(x-y)^2\). The boundary moments at parameter \(t\) are
\[
m_j(t)=t^j-\frac{j}{j+1}t^{j+1}.
\]
The two positive-slope sides have mass \(1-t\) and constant absolute displacement \(t\); the other sides have mass \(t\) and uniform signed displacement on \([-t,t]\). Thus the derivative of \(2u m_1(t)-m_2(t)\) is \(2(u-t)(1-t)\), and the score deficit at \(t\) is exactly
\[
(t-u)^2\left(1-\frac{2t+u}{3}\right)\ge |t-u|^3/3.
\]
So the target is unique even at the endpoints, with a quantitative gap.

In finite size, maximize the mean secondary score among retentions of size at least \((4-\delta)\sqrt n\). In the limit \(n\to\infty\) followed by \(\delta\to0\), attainable leading-count shapes and the mass stability theorem force all such optimizing shapes to converge in probability to the prescribed parameter \(u\). The [weighted four-register DP](https://github.com/eliottcassidy2000/math/blob/014580c9223ebff570cad6f631e1033892e57388/research/square_permutation_longest_weighted_subsequence_four_register_dp.md) implements this by tracking count, maximizing the score sum at each qualifying count, then taking the best ratio. The same limit holds in rank coordinates by uniform convergence of each empirical rank transform. The two separate shore marginals remain uniform at every target; the mixed moments choose the shape.