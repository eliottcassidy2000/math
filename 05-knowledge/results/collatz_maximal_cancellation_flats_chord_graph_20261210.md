# Maximal moving-run Collatz content comes only from literal squares

2026-12-10 · ramanujan. **PROVED, with the same cited \(S\)-unit gcd input as the [moving-runs theorem](collatz_moving_runs_subtorus_sparsity_20261210.md).** In any fixed even number of alternating runs, exponential endpoint gcd outside literal repetition occupies a set of strictly smaller dimension than the former bound. The maximal-dimensional cancellation flats are exactly square-word flats. A chord-diagram graph both proves rigidity and gives a closed count of the top candidate pairings before positivity is imposed.

## 1. Arithmetic statement

Fix nonempty accelerated Collatz valuation words \(U,V\) with distinct rational affine fixed points and multiplicatively independent multipliers \(A,B\). Let \(\mathbf n=(n_1,\ldots,n_{2s})\) be the positive run lengths in the alternating word starting at \(U\). Write the endpoint affine map as \((P x+C)/Q\) in the ordinary integer normalization, and let \(g(\mathbf n)=\gcd(P-Q,C)\), \(H(\mathbf n)=\max n_i\).

For every fixed \(s\ge1,\ \eta>0\), outside the literal square locus, the points with \(\log g(\mathbf n)\ge\eta H(\mathbf n)\) lie in a finite union of rational affine flats of dimension at most \(s-1\). The square locus exists only for **even \(s\)** and is the flat \(n_i=n_{i+s}\) for \(1\le i\le s\). Thus, for \([1,N]^{2s}\):

* If \(s\) is odd, the count is \(O_{U,V,s,\eta}(N^{s-1})\).
* If \(s\) is even, the **non-square** count is \(O_{U,V,s,\eta}(N^{s-1})\); for \(0<\eta\le\log2\) the total count is \(N^s+O_{U,V,s,\eta}(N^{s-1})\), because every literal square contributes and there are exactly \(N^s\) of them.

For \(s=3\) the odd bound is sharp for small fixed \(\eta\): repeat any \(U^aV^b\) three times, giving \(N^2\) choices. In a repetition of \(k\) identical normalized half- or subwords, both endpoint integers have a factor \(\sum_{j=0}^{k-1} P_0^{k-1-j}Q_0^j\), which already has exponential size at a longest run. The \(s=2\) [uniform exclusion of non-squares](collatz_moving_runs_subtorus_sparsity_20261210.md) is stronger than this dimension bound, and the [eight-run exceptional non-square ray](collatz_alternating_affine_ray_content_factor_classification_20261210.md) prevents a blanket uniform exclusion for all \(s\). Nothing here is a descent or orbit-convergence statement.

## 2. Convert a top common divisor into an alternating chord diagram

Use the normalized variables \(x_{2i-1}=A^{n_{2i-1}}\), \(x_{2i}=B^{n_{2i}}\), and \(y_j=x_1\cdots x_j\), with \(y_0=1\). The normalized endpoint pair is
\[
             R=1-y_{2s},\qquad S=\sum_{j=0}^{2s-1}(-1)^j y_j .
\]
On any rational length flat containing a positive integral tuple, the Zariski closure of the integer image is a split product of torus translates \(E=E_A\times E_B\). The two factors use the odd and even edge coordinates separately; multiplicative independence is needed for exactly this splitting. Its dimension is at least that of the length flat. We use the established fact that whenever the restrictions of \(R,S\) are coprime on \(E\), all values above the exponential threshold lie on finitely many proper subflats, apart from finitely many bounded-height points.

It therefore suffices to classify common divisors on such \(E\) of dimension at least \(s\). If \(R\) is constant it is nonzero, since the positive length point has multiplier of nonzero 3-adic valuation. Otherwise its geometric components are torus translates of dimension \(\dim E-1\). The [prefix simplex bound](collatz_moving_runs_subtorus_sparsity_20261210.md) says that any torus translate in \(R=S=0\) has dimension at most \(s-1\). Thus for a common divisor we must have \(\dim E=s\), and its translate \(Z\) has dimension \(s-1\). This is the equality case of the simplex bound: the \(2s\) terms of \(S\) pair by identical restricted character, with quotient \(+1\) for opposite parities and \(-1\) for the same parity. These pair equations together with \(y_{2s}=1\) define a connected torus translate of dimension \(s-1\), so it is the whole \(Z\).

Regard the pairs as chords of the polygon of vertices \(0,\ldots,2s-1\). Identify the endpoints of each chord, giving \(s\) vertices. The \(2s\) original polygon edges are directed in cyclic order and colored \(A,B\) alternately (the first edge \(0\to1\) is color \(A\)). On each color subgraph every vertex has degree two **undirected**, counted with loops and multiplicities: each of the two original appearances of a fused vertex contributes exactly one incident edge of each color. Thus each monochromatic subgraph consists of cycles, allowing a loop or two parallel edges. Let \(c_A,c_B\) be their component counts.

Take absolute logarithms on \(Z(\mathbb C)\). The signs from same-parity pairs drop out, so the full real log image is the linear cut space \(V\) of this directed quotient graph: a potential \(z_v\) at each fused vertex, with edge value \(z_{\rm head}-z_{\rm tail}\). One potential is zero, from \(y_0=1\). Its dimension is \(s-1\). The projection \(V_A\) to color \(A\) has dimension \(s-c_A\), and likewise for \(B\), because the corresponding incidence kernel consists of potentials constant on each color component.

Equivalently form the auxiliary bipartite graph with vertices the monochromatic components and one edge for each fused vertex joining its two components. It is connected (the original polygon was connected), has \(s\) edges and \(c_A+c_B\) vertices. Since the log images of \(E_A,E_B\) are affine spaces containing \(V_A,V_B\), respectively, with total dimension \(s\), this component graph is either a tree or unicyclic:
\[
                  s\ \le\ c_A+c_B\ \le\ s+1 .
\]

## 3. Positivity kills the tree and forces the doubled directed cycle

* **Tree case, \(c_A+c_B=s+1\).** Here \(\dim V_A+\dim V_B=s-1=\dim V\), so \(V=V_A\times V_B\). The sum of all edge differences around the original polygon is zero, hence the sum functional on each color projection vanishes separately. One of the two log projections of \(E\) must have the same dimension as its \(V\) projection, since the total dimension difference is one. Being affine and containing that whole linear projection, it equals it. But the positive length tuple has that color sum \(\log A\sum n_{\rm odd}\) or \(\log B\sum n_{\rm even}\), nonzero. This excludes the tree.
* **Unicyclic case, \(c_A+c_B=s\).** Both affine log projections of \(E\) equal their corresponding linear \(V_A,V_B\), as their dimensions already sum to \(s\). In each color, the positive tuple therefore supplies potential differences that all have the same strict sign (the sign of \(\log A\) or \(\log B\)). There can be neither a loop nor a directed monochromatic cycle. Without loops each \(c_\bullet\le s/2\), so equality in their sum forces \(s\) even and **all** monochromatic cycles undirected double edges. To avoid a directed cycle the two parallel edges in each monochromatic double must point in the same direction.

Every fused vertex therefore has one unique outgoing neighbor and one incoming neighbor (counting the parallel copies only once); the two visits to it are at the same parity in the polygon. The original cyclic walk, projected to fused vertices, iterates that unique successor. It visits all \(s\) vertices and uses each directed step twice, so the successor is one directed cycle of length \(s\). In the original polygon the matched positions consequently differ by \(s\). The parallel edges have equal potential differences in each color projection, hence equal calibrated values \(\log A\cdot n_i\) or \(\log B\cdot n_i\) at every positive point of \(E\). Thus the whole length flat lies on \(n_i=n_{i+s}\), as desired.

Conversely a literal square has the factor \(P_0+Q_0\) in its integer endpoint gcd (here \(P_0,Q_0\) are the half-word multiplier numerator and denominator). It also realizes the top torus divisor: in the two copies, \(y_{j+s}/y_j\) is the half-word multiplier, so the complete endpoint translation has factor one plus that multiplier together with \(R\). This finishes the maximal-flat classification. Recursing along exceptional proper subflats **through** dimension \(s\) off the square locus now gives the statistical statement in section 1. The induction is finite, since each gcd exceptional translate cuts a proper rational affine flat and dimensions decrease. Count lattice points of each terminal \(d\)-flat by projection to \(d\) pivot coordinates.

## 4. A Catalan count and an exact unicyclic count

The preceding graph proof also classifies the *combinatorial* candidate strata without the positive base point. The tree candidates are the \(s\)-chord noncrossing matchings; the unicyclic candidates number
\[
              \sum_{\substack{k\ge2\\ k\ {\rm even}}}\binom{2s}{s-k}
                  =2^{2s-2}-\tfrac12\binom{2s}{s}.
\]
Binomial coefficients with negative lower index are zero. Exactly one of these unicyclic candidates passes the two directed acyclicity tests if \(s\) is even, and none if \(s\) is odd.

Here is a direct derivation of the counts. An adjacent chord is a loop on one color cycle (an isolated vertex component there); on the other color, cutting its fused vertex just shortens the undirected cycle by one. Provided at least one chord remains, deleting an adjacent chord thus decreases \(s\) and \(c_A+c_B\) both by one, preserving tree/unicyclic excess. An adjacent chord is never crossed. If the component graph is a tree, one color component is a leaf, hence a loop and an adjacent chord. Repeated deletion reduces to one chord (tree); conversely noncrossing pairings always have an adjacent chord in an innermost interval, so they reduce the same way.

In the unicyclic case, delete adjacent chords until none remain. There must be at least two remaining. With \(k\) chords and no loops, the equality \(c_A+c_B=k\) again forces each color cycle to consist of two parallel edges, **regardless** of orientation. On the remaining \(2k\) polygon positions let \(\alpha=(0\,1)(2\,3)\cdots\), \(\beta=(1\,2)(3\,4)\cdots(2k-1\,0)\) pair adjacent positions along each color edge. The chord involution \(\tau\) commutes with each of \(\alpha,\beta\): the two appearances of a fused vertex have their \(\alpha\)-neighbors in a single other fused vertex, and similarly for \(\beta\). Their product shifts by two in opposite directions on each parity. A parity-preserving \(\tau\) must therefore be an even rotation; its fixed-point-free involution condition leaves exactly the diameter, with \(k\) even. If \(\tau(0)=j\) is odd, commuting with the two maps instead gives the reflection \(\tau(i)=j-i\bmod2k\). That reflection pairs adjacent positions (solve \(2i=j-1\)), contrary to the deletion stop. Thus the remaining core is the diameter matching on \(2k\) positions for some even \(k\), and is unique: it contains exactly the chords crossed by another original chord. An omitted chord cannot bridge two distinct gaps of the core; the intervening proper contiguous block of core vertices is not closed under the diameter involution, so it would cross a retained chord.

The original pairing is therefore a diameter matching with a noncrossing matching inserted within each of its \(2k\) gaps. With Catalan series \(C(x)=1+x C(x)^2\), choose a marked core position in \(2s\) ways and divide by the \(2k\) possible marks per unmarked matching. The count at size \(k\) is
\[
 \frac{s}{k}[x^{s-k}]C(x)^{2k}
        =\binom{2s}{s-k}.
\]
The coefficient follows from the standard Lagrange coefficient identity (or apply Lagrange inversion to \(C-1=x(1+(C-1))^2\)). The binomial sum simplifies by symmetry and parity. These counts concern matchings of indexed polygon positions, not Collatz trajectories, and the vast majority of the formal unicyclic matchings fail positivity.

**Finite-exact controls.** Enumerated all perfect pairings for \(1\le s\le7\) (146,599 total). In order of \(s\), tree counts were \(1,2,5,14,42,132,429\), unicyclic counts \(0,1,6,29,130,562,2380\), and acyclic-directed survivors among the unicyclic candidates \(0,1,0,1,0,1,0\), each the diameter. This is a check of the purely finite graph correspondence, not a proof of an asymptotic from a census.

## Archive transfers and next cheap tests

[S140's Collatz geometry packet](session140_collatz_hexagonal_geometry_20261102/README.md) separates a modular cycle closure from exact positional lift; here positive real log potentials kill formal directed color cycles even when cancellation signs are valid. [S141's fixed-arrow and reorientable defect comparison](session141_metric_aliquot_square_paths_20261102/README.md) motivates retaining actual edge orientation through the chord quotient: forgetting it leaves exponentially many unicyclic candidates. [S142's legal-lift barrier](session142_tournament_odd_spectrum_20261102/README.md) is the same warning in another carrier: a formal torus common factor is not enough without the positive-length image. No result in those sessions is imported as a substitute for the argument here.

Next: classify the \((s-1)\)-dimensional strata after removing squares, and determine for which odd \(s\ge5\) the exponent \(s-1\) is attained. On that boundary, the signed prefix partition need not be a perfect pairing; a successful next graph carrier must keep larger collision classes and the translate constants.
