# Four-point affine tomography of every symmetric edge mask

For q=2^n and n≥4, the exact total on **each affine two-plane**, an induced set of only four vertices, determines an arbitrary real weighted undirected graph on the named rows F₂^n. In particular it recovers any binary additive-seam mask, even though all of its four-point totals happen to be even. This is a local complement to the [half-and-quarter inverse](https://github.com/eliottcassidy2000/math/blob/38db42c473edc6ee7e5412fbad0354a83d004cdb/research/additive_seam_affine_quarter_tomography_20261213.md); it does not require half reads or any flat larger than four vertices.

For d≠0 let w_d(x) be the weight of {x,x+d}. It is invariant under translating x by d, so its x-Walsh transform vanishes at every a with a(d)=1. For a two-space U let R_U(x) be the unordered internal weight on x+U. Since each parallel edge of a fixed direction is encountered twice from the four starts,
    R_U(x) = (1/2) Σ_(d∈U, d≠0) Σ_(u∈U) w_d(x+u).
Therefore for a vanishing on U, the x-Walsh transforms obey
    Rhat_U(a)/2 = Σ_(d∈U, d≠0) what_d(a),
and Rhat_U(a)=0 otherwise.

Fix a frequency a and let H=ker a of dimension k (k=n at a=0). Its unknown columns are the points d∈H−{0}. Its equations are the two-spaces U⊂H, each incident to its three nonzero points. For the resulting incidence matrix A, every column belongs to D=2^(k−1)−1 rows, and every distinct pair of columns shares exactly one row. Thus
    AᵀA=(D−1)I+J.
For k≥3 it is positive definite, so the full column vector is recovered. More explicitly let Y_d=Σ_(U through d) Rhat_U(a)/2 and let W=(Σ_d Y_d)/(D−1+2^k−1). Then what_d(a)=(Y_d−W)/(D−1). Complete the zero coefficients from a(d)=1 and invert one Walsh transform for each d. This recovers each original edge weight exactly.

The condition n≥4 is sharp. At n=3 the rank is 14: the trivial translation frequency provides seven columns, while each of the seven other frequencies has a two-dimensional kernel and just one line sum. At n=2 only the whole four-point set is available, and the rank is one. At n≥4 the rank is the number of unordered pairs, q(q−1)/2. Hence one can select a fixed rank basis of exactly that many four-point probes by ordinary elimination; fewer cannot recover arbitrary real weights even adaptively, by the zero-transcript kernel argument. The basis assertion is linear-algebraic, not a bound on optimal binary-only probing.

The even readout on physical covector seams is not an obstacle: the inverse uses the *integer total*, not merely residue modulo two. This is another exact instance where retaining a tiny local magnitude separates a parity-blind observation.
