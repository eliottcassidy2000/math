# Bounded real metric for marked integral relations, at logarithmic rank cost

The [common-frame scalar height bound](marked_slope_crt_exact_archimedean_height_20261211.md) forces a large marked scalar vector. There is nevertheless a different comparison model that retains its integral relation in every characteristic without a large coefficient or a large real operator norm: increase the rank and keep the marked original coordinates.

**Statement.** For an integer relation matrix \(A\) on \(n\) marked generators, with \(m\) relation rows, there is a larger integer presentation with the following properties.

1. It has a canonical marked isomorphism of presented abelian groups to that of \(A\). This is an integral stable equivalence by insertion of unit pivots. It persists over every base ring and preserves the original generators, hence all fixed comparisons of their images.
2. The absolute row sums and column sums are each at most 4. In the displayed real Euclidean frames the operator norm is at most 4, and the \(k\)-th exterior operator norm is at most \(4^k\).
3. The number of extra rows and extra columns is \(O(\sum_{a_{ij}\ne0} \log(1+|a_{ij}|))\), with the same number of each. In particular a scalar presentation with large determinant \(M\) needs \(O(\log M)\) extra rank; logarithmic rank is unavoidable if the real operator norm is uniformly bounded and the absolute determinant remains \(M\).

## Construction

A relation that defines a new symbol with coefficient 1 is a unit pivot. Such symbols can be eliminated integrally in reverse order, or substituted after any base change.

For each original generator \(x_j\), make an equality chain of copies, one for each **bit occurrence** in the nonzero entries of its column. A copy is used by its own defining row, by the next copy, and at most once as a digit input. For an entry of absolute value \(h>0\), compute \(h x_j\) by the binary Horner chain \(y_0=x_{j,0}\), \(y_i=2y_{i-1}+\epsilon_i x_{j,i}\), using its assigned copies. Attach the sign of the entry only at the output. Each Horner relation has absolute row sum at most 4, and each \(y_i\) is used in at most two rows, with coefficients at most 1 and 2 in that count.

For an original relation, accumulate its signed outputs by a chain of new symbols \(s_i=s_{i-1}\pm y_{\mathrm{last}}\), with the first symbol defined by just its first summand, and impose \(s_{\mathrm{last}}=0\). This replaces one original relation with one terminal row plus its defining unit pivots. Zero relations can be retained as zero rows. Now all row and column bounds follow by inspection: copies have total column mass at most 3, Horner symbols at most 3, and accumulation symbols at most 2, with no reused outputs. The Euclidean bound follows from the product of the \(1\)- and \(\infty\)-operator norms. Eliminating the definitions produces the original signed relations on the original marks, as asked. The number of symbols equals a constant times the total binary length.

If the compressed model starts from a square determinant-\(M\) presentation, the enlarged square matrix has absolute determinant \(M\) because every inserted pivot is a unit. A real operator norm bounded by \(C>1\) in rank \(d\) gives \(|M|\le C^d\) by the singular-value product. Thus one cannot expect arbitrary integral thickness at bounded rank *and* bounded archimedean operator norm in this model. Conversely the rank-expanded presentation can have a constant archimedean norm per comparison while one Smith exponent goes to infinity.

For the slope example, use the construction on the exact integral relation \((a,b)\), or jointly with other relations of the chosen lattice. It retains the same labeled two coordinates over every \(\mathbb Z_p\), not a selected different scalar at each place. Eliminating the auxiliary variables can again have large norm, and the scalar height obstruction remains true. This is a stable marked presentation result, not a bounded-height scalar lift, and does not provide absolute shtuka geometry.
