# Powers of a simplex have exact characteristic-zero distance and an exact prime cutoff

The [rectangle window](slack_seminar_rectangle_eight_distance_invisible_all_finite_characteristics_20261210.md) separates finite from unbounded-support reduction. For a simplex power, the full characteristic-zero distance, finite prime cutoff, and smallest input support at collapse all have closed forms.

Let \(G=c_0+\sum_{i=1}^d c_iX_i\), all coefficients nonzero, \(k\ge1\). The distance of \(G^k\) over a characteristic-zero field is exactly
\[
\binom{k+d}{d}.
\]
The characteristic-zero statement also holds for a simplex with arbitrary independent integral exponent directions. For the displayed standard coordinate simplex, over a field of characteristic \(p>k\), on the input box \([0,R]^d\) the exact distance is
\[
\begin{cases}
\binom{k+d}{d} & R<p-k,\\
d+1 & R\ge p-k .
\end{cases}
\]
In particular there are **no intermediate distance drops** in this window.

## The valuation staircase

Prove the lower bound by induction on \(d\), allowing Laurent translates. For \(d=1\), a polynomial with at most \(k\) terms cannot have a root of multiplicity \(k\) at a nonzero point: apply the first Euler derivatives (powers of \(X\,d/dX\)), and the distinct exponents give an invertible Vandermonde matrix. This remains true modulo \(p\) when the exponent spread is less than \(p\).

Now write \(G=A(X_1,\dots,X_{d-1})+c_dX_d\). Let a nonzero multiple of \(G^k\) have distinct \(X_d\)-levels \(e_i\) with coefficient polynomials \(h_i\). Since \(r=-A/c_d\) is a root of multiplicity at least \(k\) over the rational-function field,
\[
\sum_i e_i^j h_i r^{e_i}=0\qquad (0\le j<k).
\]
At the prime \(A=0\), the root \(r\) has valuation one. Divide each equation by the same uniformizer power, namely the least of \(e_i+v(h_i)\), and reduce. If at most \(k\) levels attained that value, the first square Vandermonde minor on those levels would contradict the nonzero leading residues. Therefore at least \(k+1\) levels attain it. On any \(k+1\) of them ordered by increasing \(e_i\), the valuations of \(h_i\) decrease in steps of at least one and are all nonnegative. Consequently they are bounded below by \(k,k-1,\dots,0\), respectively. The \((d-1)\)-variable induction applies to these coefficient polynomials, giving at least
\[
\sum_{t=0}^k\binom{t+d-1}{d-1}=\binom{k+d}{d}
\]
terms in total. All multinomial terms of \(G^k\) are present in characteristic zero, so equality is attained.

For an oblique simplex in characteristic zero, use a primitive integral functional perpendicular to a facet and express \(G=A+uZ^m\) with a monomial unit \(u\). Decompose the multiple into its residue classes of \(Z\)-exponents modulo \(m\); each is separately divisible because \(G\) has only powers divisible by \(m\). In a nonempty class apply the same argument in \(Z^m\). The facet polynomial \(A\) is irreducible if its dimension is at least two by the [simplex irreducibility theorem](slack_seminar_simplex_fixed_tap_exact_first_distance_gap_20261210.md); at dimension one, choose one simple root of the binomial and use the one-variable proof on each coefficient. Extra ambient torus directions can be split into disjoint translates of the saturated difference lattice.

## Finite reduction and the smallest collapsing input

On the standard input box, output exponent widths in every coordinate are at most \(R+k\). If \(R+k<p\), all exponents in each Vandermonde minor remain distinct modulo \(p\); all lower-level coefficient polynomials inherit the same width bound. As \(p>k\), the full multinomial support of \(G^k\) still attains the bound. When \(R=p-k\), the quotient \(G^{p-k}\) fits exactly, and \(G^{p}\) has just the \(d+1\) vertices. That is already the universal Newton-polytope lower bound.

More generally for \(d\ge2\), in characteristic \(p\) and arbitrary \(k\ge1\), write \(e_0=\min\{e:p^e\ge k\}\). The [classification of simplex multiples](slack_seminar_simplex_fixed_tap_exact_first_distance_gap_20261210.md) says that every minimum-output word is \(G^{p^e}\) up to scalar and monomial, with \(e\ge e_0\). Therefore the *first* \(d+1\)-output word on a standard box occurs at \(R=p^{e_0}-k\). If \(p^{e_0}-k=\sum_j a_jp^j\) in base \(p\), the **exact smallest number of active input sites** to produce \(d+1\) outputs, even with no aperture bound, is
\[
\prod_j\binom{a_j+d}{d}.
\]
Indeed its only possible multipliers are \(G^{p^e-k}\) up to scalar and monomial. For a general exponent \(n=\sum_j n_jp^j\), expand \(G^n\) as the product of its digit powers evaluated at \(X_i^{p^j}\), with Frobenius on the coefficients. Each digit power has the full multinomial support (its exponent is less than \(p\)), and the supports have no digit collisions in each coordinate. Increasing \(e\) past \(e_0\) just appends digits \(p-1\), so cannot shrink support. In particular for \(p>k\), the collapse needs exactly \(\binom{p-k+d}{d}\) active inputs.

Thus the same characteristic-zero distance can be invisible at every prime on free support, yet retained exactly under either a finite exponent window (up to its sharp threshold) or a bounded-input test for the final collapse.

## Sparse tests stay valid even at unbounded apertures

There is a separate general stability principle. Fix any nonzero integral stencil \(F\), with coefficient Euclidean norm \(C=\|F\|_2\). For a prescribed input support \(A\) of at most \(s\) sites (wherever they lie), form its convolution matrix with output rows \(A+\operatorname{supp}F\). If \(p>C^s\), **every row-restricted matrix has the same rank modulo \(p\) as over \(\mathbb Q\)**. In fact, every column has norm at most \(C\), and a nonzero minor of size at most \(s\) is a nonzero integer of absolute value at most \(C^s\) by Hadamard. Thus the full set of output supports that can contain a nonzero word is unchanged: each possibility is the rank test on the complementary output rows. This holds for every \(A\), uniformly, without any aperture bound. In particular the distance restricted to at most \(s\) active inputs eventually stabilizes over the primes for every fixed \(s\).

For \(G^k\) one can improve that exponential-size prime threshold to a linear one, for *any* nonzero coefficients in characteristic \(p>k\) compared with the characteristic-zero free distance. Join two input sites when their translates of the tap set overlap. Different connected components have disjoint outputs, so a minimum word can be taken on one component. In a component of size at most \(s\), each coordinate diameter is at most \(k(s-1)\), because adjacent sites differ by a difference of two taps. After translation, all output widths are at most \(ks\). The same valuation staircase therefore prevents **any** distance drop when \(ks<p\), even with unrestricted original coordinates. The full collapse to \(d+1\) still has the sharper exact site threshold given above.

This separates two meanings of “the witness can wander”: absolute location adds no information, but a connected support must spend actual sites to acquire width. It is the same core-versus-padding distinction as the older [finite boundary atlas for tournament source returns](https://github.com/eliottcassidy2000/math/commit/09f359d9512d015d858ca97b9cd7633d8ae30a24), where a bounded response leaves only a finite active tail after inert prefix padding is removed. Here the finite core is an overlap component, and the comparison that survives is every complementary-row rank, not just an aggregate response.
