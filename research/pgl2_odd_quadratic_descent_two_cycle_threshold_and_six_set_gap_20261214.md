# Odd quadratic descent: the two-cycle layer is sharp, and six points never obstruct

The [odd sparse census down to three cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/38fd85e21458dbf65ed66842981864ee39587664/cards/marked-ray-escape/odd-sparse-quadratic-obstructions.md) extends to **two selected cycles**, using a nonharmonic version of the [even two-cycle constant-part observer](https://github.com/eliottcassidy2000/math/blob/07d796a4626b8d7e4647f0676626c9fc030b703c/research/pgl2_even_descent_obstruction_at_two_cycles_and_exact_minimum_size_20261214.md).

Let \(L=\mathbb F_{q^2}\) with \(q\) odd, \(N=(q^2-1)/4\), and \(s=4m+r\). Uniformly for \(2\le m\le N-2\), the number of obstructed projective classes is asymptotic, at \(r=0,1,2\), to
\[
 \binom{N}{m}\left[\frac{\binom2r}{2(q-1)}
             +\frac{\mathbf 1_{r=0,2}}{2(q+1)}\right].
\]
At \(r=3\) it is zero by the [odd coset cycle index](https://github.com/eliottcassidy2000/math/blob/8e8dc747f0a547afff07898e8a53aab2653e2462/research/pgl2_quadratic_frobenius_coset_cycle_index_all_fields_20261214.md). **Size 6 is also exactly unobstructed**, at every odd \(q\). Thus among sizes below eight, only the [classified pentagons](https://github.com/eliottcassidy2000/math/blob/496c900f7a24a3720f330e9fab0f66852f6baffa/research/pgl2_quadratic_frobenius_first_chart_obstruction_odd_five_even_eight_20261214.md) can obstruct; complement gives the upper-edge profile.

## Separate the constant nonharmonic quartets

Use either order-four representative, in its own eigenpoint chart:
\[
 T(x)=c x^q\quad\text{or}\quad T(x)=c/x^q,\qquad T^2(x)=-x.
\]
Normalize a point of the first selected long cycle to 1. Its cycle is \(\{1,-1,b,-b\}\) with \(b=T(1)\). Adjoin the chosen subset of eigenpoints from \(\{0,\infty\}\) to this cycle to form the constant part \(C\). The other long cycle is \(\{x,-x,y,-y\}\), where \(y=T(x)\). The projectivity \(J:x\mapsto-x\) is always a symmetry.

For all but \(O(q)\) choices of the first long cycle, every point of \(C\) is covered by a **nonharmonic** quartet in \(C\). To see this, use \(\{\pm1,\pm b\}\) and, for each included eigenpoint \(e\), the quartet \(\{e,1,-1,b\}\). Their cross-ratios are nonconstant in \(b\); hence only a bounded number of \(b\) make one of them harmonic. Before normalizing the first point \(z\), \(b=c z^{q-1}\) or \(b=c/z^{q+1}\). Each value has at most \(q+1\) preimages. This proves the exceptional \(O(q)\) bound among the \(N\) first cycles.

Now regard \(x,y\) as independent variables. Any quartet that uses a moving point has nonconstant cross-ratio *except* \(\{0,\infty,x,-x\}\) and its \(y\) analogue, both identically harmonic. A single occurrence of a variable gives a fractional-linear dependence. A pair \(\{\pm x\}\) with two distinct finite constants gives a nonconstant ratio of quadratics: numerator and denominator have the same leading term but their difference is a nonzero multiple of \(2x(c_1-c_2)\). With one constant infinity the ratio is nonconstant unless the other is zero. Two entire moving pairs are the same quadratic test over \(L(y)\). These cases exhaust the quartets.

Exclude the specializations where a nonconstant moving quartet matches any of the finitely many nonharmonic four-subset cross-ratios of \(C\). The equalities after clearing denominators are nonzero polynomials of bounded degree in \(x,y\). Writing \(x=u+v z,\ x^q=u+v z^q\) with \(u,v\in\mathbb F_q\) and \(z\notin\mathbb F_q\), the substitution for \(y\) is invertible rational (linear in the split case, reciprocal-linear in the nonsplit case). Each equality remains a nonzero polynomial of bounded degree in \(u,v\) after clearing denominators and therefore excludes \(O(q)\) points. The finitely many exclusions together are \(O(q)\), uniformly in all chart parameters. On the remaining specializations a projectivity stabilizing the bank must preserve \(C\): it takes its nonharmonic quartets to quartets of the same cross-ratio, and their union is \(C\).

There are at most \(|C|(|C|-1)(|C|-2)\) projectivities preserving \(C\). Other than \(1,J\), each must carry \(x\) to one of \(x,-x,y,-y\), again a finite set of nonzero equations of bounded degree. This discards only \(O(q)\) further points. Therefore a uniformly chosen pair of long cycles, with any permitted eigenpoint selection, has linear stabilizer exactly \(\langle J\rangle\) with probability \(1-O(1/q)\). Its only stabilizing quadratic lifts are \(T,T^3\), both of order four; hence its projective class is obstructed. Counting the two d=2 coset weights gives the displayed coefficients at \(m=2\).

Higher even orders are negligible uniformly for \(m\ge2\): an order \(2k\) square has long cycles of length \(4k\), so it contributes only if \(k\mid m\). Then \(\binom{N/k}{m/k}\le\binom{N}{m}^{1/k}\), by selecting equally many points from each of \(k\) equal blocks. For \(k\ge2\) this is negligible against the \(q^{-1}\binom{N}{m}\) coefficient as soon as \(\min(m,N-m)\ge2\). Complement and the existing three-cycle estimate finish the uniform range.

## Six sites always repair

The size-six candidate must use a single long cycle of length four and both eigenpoints: all longer even-order lifts have cycles at least eight away from the eigenpair, and all odd-order squares already descend. Thus \(B=\{0,\infty,\pm1,\pm b\}\). The projectivity \(S(x)=b/x\) preserves \(B\). In the normalized coordinate \(T(x)=b x^q\) in the split case and \(T(x)=b/x^q\) in the nonsplit case. Hence \(ST\) is respectively \(1/x^q\) and \(x^q\). Both are conjugate to pure Frobenius: for the inverted one, the coordinate \((x-z)/(x-z^q)\) with \(z\notin\mathbb F_q\) interchanges the two forms. This is an exact descent with no asymptotics and no additional hypothesis on \(b\).

Archive transfers: [aliquot 20/41/42](https://github.com/eliottcassidy2000/math/blob/ade35272f569b6987522aef37194e32f8c8b6b08/05-knowledge/results/aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md) separates a clock match from an actual equivariant identification, [circular tournament flags](https://github.com/eliottcassidy2000/math/blob/ade35272f569b6987522aef37194e32f8c8b6b08/05-knowledge/results/pollock_gauss_circle_gap_spectrum_20261129/CIRCULAR-TOURNAMENT-FLAGS-AND-JACOBIAN.md) keep the geometric-center data separate from the figure's label census, and [the mod-19 hexagons](https://github.com/eliottcassidy2000/math/blob/ade35272f569b6987522aef37194e32f8c8b6b08/05-knowledge/results/hadwiger_nelson_mod19_tournament_20261208.md) distinguish equal geometric closures by their named actions. Here a harmonic quartet is a genuine common subconfiguration of moving and fixed parts: retaining the *nonharmonic* marks is the necessary refinement.
