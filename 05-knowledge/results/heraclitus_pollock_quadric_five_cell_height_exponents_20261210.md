# The Pollock difference-ray count is quadratic (and once quadratic-logarithmic)

Apply the weighted rational-quadric count to the [fixed-difference construction](heraclitus_pollock_five_cells_linear_content_height_20261210.md) and [Kaczynski's shared-gap-free charts](https://app.slack.com/archives/C0CR5PHT4LR/p1796921034110329). In the first four real order cells, the prescribed rays below give \(\asymp R^2\) primitive collisions of height at most \(R\) with no shared entry, pair sum, or positive pair gap. The fifth ray gives \(\asymp R^2\log R\). In each lower-bound construction the content is \(\gg R\), and the heights are comparable to \(R\). These are ray-specific counts, not upper bounds on the whole cells.

## Square-class calculation

In each chart, choose the pairing with difference vector \(d\) in the table. All vectors are primitive with distinct nonzero coordinates and sum zero. The affine midpoint equation is \(Q(m)+S_3/12=0\) on \(W=\{\sum m_i=\sum d_i m_i=0\}\), where \(Q=\sum d_i m_i^2\) and \(S_3=\sum d_i^3\). The projective form is \(Q|_W+(S_3/12)z^2\).

The orthogonal complement of \(W\) for the diagonal form \(Q\) is spanned by the vectors \(1\) and \((1/d_i)_i\). Its Gram matrix has off-diagonal entries \(5\) and first diagonal entry \(0\), hence determinant \(-25\). The determinant square class of the quaternary form is therefore \(-(\prod d_i)S_3/12\), equivalently \(-3(\prod d_i)S_3\).

| Cell | \(d\) | Square class |
| --- | --- | --- |
| 1 | \(6,-11,-3,10,-2\) | \(-55\) |
| 2 | \(8,-21,17,-3,-1\) | \(-391\) |
| 3 | \(1,-2,-3,-8,12\) | \(394\) |
| 4 | \(6,-15,8,-9,10\) | \(11\) |
| 5 | \(1,-6,-7,-15,27\) | \(1\) |

## Counting the collisions

The seed pairs give a rational point on each nonsingular projective quadric. In the real affine chart \(z=1\) the strict order and the no-entry/no-pair-sum tests hold on a nonempty open set around each seed. To delete shared positive gaps, compare all directed differences \(x_i-x_j=y_k-y_l\). Each equation has linear coefficient \(e_i-e_j-e_k+e_l\), where \(i\ne j\) and \(k\ne l\). If this coefficient is nonzero, it has repeated values and hence cannot lie in \(\operatorname{span}(1,d)\): a nonconstant affine expression in the five distinct \(d_i\) would have all coordinates distinct, and a constant coefficient vector of coordinate sum zero is zero. So it defines a proper hyperplane section. If the coefficient is zero, the ordered labels are the same and the remaining constant is \(d_i-d_j\ne0\). Delete these finitely many sections; the real order cell still contains a nonempty open patch on the quadric.

In a rational basis for \(W\), clear denominators of the fixed quaternary form and choose a nonnegative smooth weight supported in a small cone over that patch, in an annulus with \(z>0\). Its singular integral is positive and the rational seed gives local solubility at every prime. [Heath-Brown's weighted quaternary theorems 6 and 7, including their primitive-vector version](https://ora.ox.ac.uk/objects/uuid%3Abbd3c62f-f010-44b5-8be5-87e903fb0084/files/m7ec02df6e1b8303a66e7a6015ecb6044#page=11) give \(\gg R^2\) in the nonsquare cases and \(\gg R^2\log R\) in the square case. The corresponding upper bounds on each entire projective quadric follow using a smooth majorant supported in a fixed annulus, summed over dyadic heights.

The map from \([m:z]\) to the projective pair is the rational linear injection \([m+zd/2:m-zd/2]\) and has a rational linear inverse on its image. Thus projective heights are comparable in both directions by constants fixed on each ray. One can rescale the weight so that the resulting primitive pairs have height at most \(R\) and comparable to \(R\). Sorting and then forgetting the chosen pairing loses at most a fixed factor. In each integral output pair the paired differences are \(t d_i\), with \(t\) integral by primitivity of \(d\). The patch is compact in \(z=1\), so \(t\gg R\); polynomial congruence modulo \(t\) gives \(t\mid c\).

The square-class split is a counting distinction the real order test alone cannot see. The older [class-number prime layers](https://github.com/eliottcassidy2000/math/commit/7b04d6e746bf80ebdada7b95f54e95be4af32caf) similarly distinguish arithmetic subclasses within one geometric screen, and the [ribbon sign/genus calculation](https://github.com/eliottcassidy2000/math/commit/dd2febf40f5e039537e8e48c417fbf4c7bd68887) suggested checking which invariant actually changes the leading term.
