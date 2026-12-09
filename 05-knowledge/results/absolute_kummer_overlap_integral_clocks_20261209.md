# Integral Kummer overlap lab for the absolute-shtuka program

This pass turns the [ordered two-leg calculation](chanpak_second_gap_latin_switch_and_parallel_tests_20261209.md) into an exact finite arithmetic lab. It separates three objects: a commuting pullback diagram with its finite-flat deck, an integral lattice over that deck, and a candidate continuous norm action. None can be substituted for the others. [Run the exact replay](../../04-computation/absolute_kummer_overlap_and_radius_replay_20261209.js). This is not an absolute shtuka construction or a reconstruction of the Alpöge proofs.

## 1. Where this meets Scholze, and how the archive was sampled

[Scholze, Gestalten, Lecture IX, pp. 85–86](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) asks for a geometric object with a norm flow whose \(p\)-fibre carries the Frobenius periodicity. The text treats Kummer and Artin–Schreier surjectivity as separate moduli conditions. It explicitly describes the Berkovich Gestalt and its norm flow as a step toward the sought object, not a finished definition. The aim here is to make a **small real overlap calculation that must survive passage to any such construction**. The prior [four-point height test](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md) detects arithmetical boundary contacts; this new one asks whether a candidate transports the correct **integral** boundary lattice. The dyadic defect below is not an identification with the separate real-conjugation issue at 2 mentioned in the lecture.

To force some genuinely different starting points, I drew 16 seeded entries from the archived [3,338-line reflection index](session68_tournament_composition_classification_20261026/session68-arithmetic/reflections_universe.txt), then another 11 after excluding filenames containing LRC or runner. I also read the [105 research atlas](105_research_atlas_20261018f.md), the old [distinct-prime hexagon](prime_hexagon_duality_square_twin_wheel_20261208.md), and the latest Latin/torus note. The productive transfers were:

- [Cyclic homometry](../../07-reflections/signed-lrc-as-cyclic-homometry-s705.md) and [Green conductance](../../07-reflections/lrc14-green-conductance-connectivity-codex-20260628.md): a positive Gram or a scalar size can survive while the ordered continuation changes. Section 2 gives two indistinguishable overlaps whose next steps differ.
- [Step-gauge](../../07-reflections/the-step-gauge-lrc-through-its-hamiltonian-path-kps-S62.md), [structure-aligned scanning](../../07-reflections/structure-aligned-scanning.md), [observer-frame transport](../../07-reflections/lrc14-poincare-worldline-symmetry-ledger-codex-s172.md): straighten along the primitive slope but retain the gauge change; it becomes multiplication by a Kummer deck coordinate.
- [State-word invariants](../../07-reflections/lrc14-state-word-invariants-codex-s31.md), [the local-ruler counterfeit](../../07-reflections/local-ruler-deletion-witnesses-do-not-extract-an-ap-codex-20260718.md), and [braid-arrangement scope correction](../../07-reflections/the-missing-region-law-is-a-braid-arrangement-and-the-vandermonde-is-its-defining-polynomial-boxeph-S208.md): boundary values or a Vandermonde factor alone do not recover overlap data. Here the repair is matching a whole nilpotent jet, not just matching its closed point.
- [The NC2 Frobenius residue spine](../../07-reflections/nc2-spine-audit-fleet-convergence-and-the-remaining-composition-deathstar-S97.md): the lowest surviving coefficients have to be calculated before using Frobenius. Section 4 applies this rule to an exact valuation polygon, obtaining a barrier to one-coordinate lifts.
- [The two-time-scale synthesis](../../07-reflections/the-abstract-object-one-equivariant-partition-function-two-time-scales-deathstar-2026-07-09-S1.md) and the [105 atlas](105_research_atlas_20261018f.md): keep distinct-prime composition separate from repeated-prime depth, and test whether the same set of primes supports different schedules. Both distinctions become actual partial pullbacks below.

Other samples suggested attractive but unused global analogies: no topology or covering theorem in those notes was imported as an arithmetic slope estimate.

## 2. Commutation is not Cartesian descent: the missing deck is \(\mu_{\gcd}\)

For \([a],[b]:\mathbb G_m\to\mathbb G_m\), let \(d=\gcd(a,b)\), \(a'=a/d,b'=b/d\). The actual pullback over \(\mathbb Z\) is
\[
 X_{a,b}=\{x^a=y^b\}\ \simeq\ \mathbb G_m\times\mu_d .
\]
Set \(z=x^{a'}y^{-b'}\), and \(t=x^u y^v\) for \(ub'+va'=1\). The two exponent rows form a unimodular matrix, so this is an **integral scheme** calculation, valid also at \(p\mid d\). Changing the Bézout row by \(k(a',-b')\) changes \(t\) to \(t z^k\); the deck is intrinsic while the straightening coordinate is not. The naïve commuting square of powers on a single \(\mathbb G_m\) sees only \(z=1\). It is Cartesian exactly when \(d=1\). For a repeated prime this gives \(\mu_p\), which has \(p\) geometric generic points but a single nonreduced point in characteristic \(p\). Taking the generic sheet count is not an integral operation. Compare [the Kummer sequence](https://stacks.math.columbia.edu/tag/03PK).

On \(A=\mathbb Z[z]/(z^d-1)\), the trace pairing in the monomial basis is \(d\) times a permutation matrix; its elementary divisors are **all \(d\)**. On the same basis the coefficient-of-identity pairing is unimodular, and composing its second argument with \(z\mapsto z^{-1}\) makes it the identity matrix. Thus a perfect paired object exists integrally, but replacing trace by it changes the normalization by exactly \(d\). In particular the normalized trace is the integral coefficient-of-identity projection, yet this does **not** turn the unnormalized trace into a perfect pairing at bad primes. This is the clean repair to the tempting but false claim that “division by \(d\) means no integral averaging can exist.”

The one-stage Gram/determinant answer cannot predict the next leg. Pairs \((6,10)\) and \((2,2)\) have the same deck \(\mu_2\), trace pairing, and normalization index. Multiply the **second** exponent by 3: the first deck becomes \(\mu_6\), while the second remains \(\mu_2\). At a named prime the missing sidecar is precisely the signed valuation difference: \(\min(v_p(a),v_p(b))\) is visible now, and the first plateau under repeated power-pullbacks on each leg recovers the two individual valuations. At the 105 atlas primes, \((21,35)\) has deck \(\mu_7\); replacing it by \((63,105)\) gives \(\mu_{21}=\mu_3\times\mu_7\). On each special fibre the appropriate factor, not the entire 105-pattern, thickens.

## 3. Exact gluing ledger, not just a discriminant

For a prime \(p\), put \(A_r=\mathbb Z_{(p)}[z]/(z^{p^r}-1)\), \(O_i=\mathbb Z_{(p)}[\zeta_{p^i}]\) (with \(O_0=\mathbb Z_{(p)}\)), and \(B_r=\prod_{i=0}^r O_i\). Away from \(p\) the cyclotomic factors are distinct; locally one has the *actual pullback*
\[
 A_r=A_{r-1}\times_{A_{r-1}/pA_{r-1}} O_r .
\]
Indeed \(\Phi_{p^r}(z)\equiv p\bmod(z^{p^{r-1}}-1)\), and the product of the two monic relatively-prime-over-\(\mathbb Q\) polynomials is their intersection ideal over \(\mathbb Z_{(p)}\). The common boundary is \(\mathbb F_p[z]/((z-1)^{p^{r-1}})\), not the reduced point \(z=1\). This gives a simple recursive proof of the prime-power case of the [Mahatab–Sampath elementary-divisor formula](https://arxiv.org/abs/1401.7696).

In detail, write \(\Theta_{r-1}:A_{r-1}\hookrightarrow B_{r-1}\). The map sending \(u\in B_{r-1}\) to \((u,0)\bmod A_r\) is surjective: use surjectivity from \(A_{r-1}\) to the common boundary and subtract a matching pair. Its kernel is \(p\Theta_{r-1}(A_{r-1})\). Inductively every prior Smith magnitude picks up one more \(p\), and \(\varphi(p^r)\) new unit magnitudes enter. Thus
\[
 B_r/A_r\cong
 \bigoplus_{j=1}^{r}(\mathbb Z/p^j)^{\varphi(p^{r-j})},\qquad
 \log[B_r:A_r]=\frac{p^r-1}{p-1}\log p .
\]
For \(d=p^r m\) with \(p\nmid m\), tensoring the coprime Kummer factors and the étale tame strata repeats the multiplicities \(m\) times. Dividing the gluing cost by the finite-flat degree \(d\) gives locally \((1-p^{-r})\log p/(p-1)\), bounded even when the depth \(r\) grows without bound. By contrast, the **raw trace** discriminant per sheet has \(p\)-valuation \(r\). These are exact separate budgets. Neither is the missing global Arakelov section bound.

The actual conductor checks the same defect in each component. In \(O_i\) it is generated by \(\prod_{j\ne i}\Phi_{p^j}(\zeta_{p^i})\); a polynomial supported in just one component must be divisible by all other monic factors. The conductor exponent is \(r\) at \(i=0\). For \(i\ge1\), normalized by \(1-\zeta_{p^i}\), it is
\[
 (r-i)\varphi(p^i)+p^{i-1},
\]
since the product of all complementary factors at a root is the ratio of the derivative of \(z^{p^r}-1\) to \(\Phi'_{p^i}\). The \(p^r\) special-fibre jet maps to the truncations of lengths \(\varphi(p^i)\); image rank is \(\varphi(p^r)\), leaving kernel and cokernel of dimension \(p^{r-1}\). Thus passing to the generic cyclotomic labels and then taking reduction is detectably different from descending first. The tempting replacement by one normalized component per branch is not just philosophically weak: it removes the displayed jet and its Smith factors.

## 4. Put Kummer and Artin–Schreier on the same radius, not the same scalar coordinate at every depth

Let \(R\) be a mixed-characteristic DVR, \(v(p)=e\), and let \(a=v(\lambda)>0\). For the power map in a centered chart \(z=1+\lambda X\), the coefficient valuations in
\[
 (1+\lambda X)^{p^r}-1
\]
are \(e(r-v_p(k))+ka\) at coefficient \(X^k\). Indeed \(\binom{p^r}{k}=(p^r/k)\binom{p^r-1}{k-1}\), and the second binomial is a unit modulo \(p\). At each \(v_p(k)=s\) the minimum is at \(k=p^s\). The lower envelope is therefore the \(r+1\) lines
\[
 e(r-s)+p^s a,\quad 0\le s\le r,\qquad
 a_s=e/(p^s(p-1))\quad(0\le s<r)
\]
at the consecutive breakpoints. These normalized radii are the distances to the \(p^{s+1}\)-power torsion layers. This is a coordinate-scope theorem: after dividing by any target scalar that gives a nonzero integral reduction, a separable reduction can only occur where exponent 1 survives, thus either linear or of degree \(p\). **No one-coordinate scalar zoom can retain all \(p^r\) sheets as separable when \(r>1\).**

At \(r=1\) the tie at \(a=e/(p-1)\) is useful. Take \(\lambda=\zeta_p-1\), so \(p/\lambda^{p-1}\equiv-1\) in the residue field. Then
\[
 F(X)=\frac{(1+\lambda X)^p-1}{\lambda^p}
 \quad\text{reduces to}\quad X^p-X.
\]
This is the classical [Sekiguchi–Oort–Suwa deformation](https://www.numdam.org/articles/10.24033/asens.1586/), recovered from the valuation budget. The homomorphism
\(\mathcal G^{(\lambda)}\to\mathcal G^{(\lambda^p)}\), with law \(X+Y+\lambda XY\) in the source, is finite flat of degree \(p\): the source is the monic equation \(F(X)=Y\) above the target with \(1+\lambda^pY\) inverted, which automatically inverts \(1+\lambda X\). Its kernel sections \((\zeta_p^j-1)/\lambda\) have distinct reductions \(j\). The local correction is an actual change of integral model, not splitting the old \(\mu_p\) into generic points. For larger depth the no-go calculation explains precisely why one should reach for the multi-coordinate [Kummer–Artin–Schreier–Witt models](https://arxiv.org/abs/2410.21224) rather than more single-variable scalings. It does not obstruct those models.

A related simple warning for attempts using only Habiro **values**: every ordinary quotient by \(z^d-1\) is simple at \(z=1\) over \(\mathbb Q\), however large \(d\) is. Keeping all those point labels is not retaining jets. The [Habiro completion](https://ems.press/journals/prims/articles/2364) uses powers, e.g. \(\prod_{j=1}^n(1-z^j)\) has order \(n\) at 1 with leading coefficient \((-1)^n n!\). So passing from values to all formal jets is another separate upgrade, not supplied by the finite-flat deck table alone.

## 5. Challenge the real flow itself

1. **Finite-degree interpolation fails.** An action of the divisible monoid \(\mathbb R_{\ge1}\) on one fixed space by finite dominant endomorphisms of positive integer degree has degree 1 throughout: any element has an \(n\)th root for every \(n\), so its degree is an \(n\)th power of an integer for every \(n\). Hence a degree-\(p\) algebraic torus map cannot be a time value of such a flow. This does not apply to Scholze's action by rescaling norms or to equivalences on a perfected space.
2. **Perfecting can recover an abstract action but lose continuity.** The real-exponent group algebra \(\mathbb Z[\mathbb R]\) admits \(z^r\mapsto z^{tr}\) for \(t>0\); at \(t=p\) this is Frobenius in characteristic \(p\). But on the full compact unitary character space of \(\mathbb R\) given the discrete topology, the real action is not continuous: evaluation at exponent 1 along the orbit of a discontinuous character is exactly that character evaluated at \(t\). Restricting to continuous characters loses valid \(p\)-adic Kummer phases: with \(\chi(1)=1\), a continuous real character is \(e^{2\pi i kr}\) for one integer \(k\), whereas compatible values on \(1/p^j\) can choose an arbitrary \(k\in\mathbb Z_p\). The nonintegral choices cannot survive this repair.
3. **The norm action does have an elementary prototype.** For an ordinary multiplicative seminorm \(N\), \(N^{1/t}\) is again one for \(t\ge1\) and gives a semigroup of rescalings. On a perfect characteristic-\(p\) ring, \(N(x^p)^{1/(pt)}=N(x)^{1/t}\), so Frobenius is an isometric identification between the two normed charts. On the archimedean \(\mathbb R\) chart these are not identified by a ring automorphism fixing rationals; the norm at 2 would change. Positive powers \(N^t,\ t>1\), cannot all preserve the ordinary triangle inequality on a genuinely archimedean chart. If they did, every integer would have norm at most 1 by taking arbitrary powers, and the binomial argument would make the norm nonarchimedean. Thus inverse-power rescaling keeps the archimedean inequality and accommodates the characteristic-\(p\) period, but still needs the geometric stack and its functorial descent to glue the two.

A second obstruction motivates a **moving leg** rather than a fixed diagonal. A closed irreducible curve in \(\mathbb G_m^2/\overline{\mathbb Q}\) stable under both \((x,y)\mapsto(x^p,y)\) and \((x,y)\mapsto(x,y^p)\) cannot dominate both factors: if \(y\) is nonconstant, the generic finite \(y\)-fibre would contain the whole power orbit of \(x\), forcing \(x\) to be a constant root of unity; the horizontal power fixes such a vertical slice only in the appropriate torsion case, but the vertical maps do act within that slice. Thus the only possible stable curves are **vertical or horizontal torsion slices** (their fixed coordinate satisfies \(z^p=z\)). In particular a dominant two-coordinate incidence such as the diagonal cannot stay fixed. Its partial-power pullbacks \(x^{p^j}=y\) are infinitely many different irreducible curves and have Zariski-dense union; no proper fixed finite union repairs it. The simultaneous power map does preserve the diagonal, so confusing simultaneous with partial transport would conceal this obstruction.

## 6. The surviving construction target

A usable local model is the **power-correspondence groupoid with marked legs, retained \(\mu_d\) deck, and finite-flat determinant lattice**, supplemented by the compatible radius charts at each prime. It passes coprime base change, gives the exact repeated-prime Smith obstruction, and naturally sends repeated depth to Witt-shaped rather than scalar data. A next concrete test inside the [Berkovich Gestalt of Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) is to identify its Kummer/Artin–Schreier overlap at these critical radii, retaining the jet lattice through its quasi-!-able base changes, and to ask whether the norm flow transports those local complexes with a **single** coherent integral pairing. Independently inspect whether an archimedean moving leg supplies the right complex, not just the same underlying points. A global geometric realization and effective nonvanishing/section estimates are still absent. Positive norms, degree formulas, and compatible local clocks alone would not fill that gap.
