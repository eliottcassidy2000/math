# 1, 2, 4, 24, 88, 288: a Tate norm identity and an integral test for arithmetic transfer

The most useful way I found to use the six numbers was as **one coupled test**, not as six coincidences. The scales \(1,2,4\) control cyclic isogeny legs, 24 is the Tate discriminant product exponent, and \(24,88,288\) give a three-curve family with explicitly different integral data and matched rational traces. This continues the [four-point arithmetic test](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md), [integral Kummer overlap](absolute_shtuka_kummer_torsor_overlap_20261209.md), [Habiro transports](absolute_shtuka_completed_habiro_transport_20261209.md), [Mazur's cusp dictionary](mazur_cusp_tournament_complexity_dictionary_20261209.md), and [998001 carry atlas](decimal_998001_complement_lift_and_digit_cubes_20261209.md). The [replay](../../04-computation/tate_norm_digit_integral_transfer_replay_20261209.js) checks the divisor weights, digit orbits and elliptic computations.

## 1. The exact 1–2–4–24 norm, then all degrees

In [Tate's uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf), the curve with parameter \(q\) has
\[
\Delta(q)=q\prod_{n\ge1}(1-q^n)^{24}.
\]
Use a formal variable or a complete valued field with \(0<|q|<1\); adjoining roots for a finite norm is allowed. For \(d=2\),
\[
\Delta(q)\Delta(-q)\Delta(q^4)=-\Delta(q^2)^3,\qquad
\frac{\Delta(q^2)}{\Delta(q)}=q\prod_{n\ge1}(1+q^n)^{24}.
\]
The first identity remembers the sign that disappears on taking absolute values; the second isolates the unit correction in a nonarchimedean chart. In fact for **every \(d\ge1\)** in a characteristic where the \(d\) roots of unity are distinct,
\[
\boxed{\;\prod_{\zeta^d=1}\Delta(\zeta q)
 =(-1)^{d-1}\prod_{j\mid d}\Delta(q^{dj})^{\mu(j)\sigma(d/j)}.\;}
\]
Proof: at the factor indexed by \(n\), the map \(\zeta\mapsto\zeta^n\) has kernel of size \(g=(d,n)\). Its norm is \((1-q^{dn/g})^g\). Group by \(n=gm\); the exponent at \(1-q^{dm}\) before its common factor 24 is \(\sum_{g\mid d,\,(m,d/g)=1}g\). Möbius expansion gives \(\sum_{j\mid(d,m)}\mu(j)\sigma(d/j)\). The prefactors match because \(\sum_{j\mid d} j\mu(j)\sigma(d/j)=1\) by Dirichlet convolution, and the product of the \(d\) roots of unity is \((-1)^{d-1}\). This is a closed distribution identity, not an inferred analogy between unrelated appearances of 24.

| \(d\) | Nonzero \(j:\mu(j)\sigma(d/j)\) |
|---:|---|
| 1 | \(1:1\) |
| 2 | \(1:3,\ 2:-1\) |
| 4 | \(1:7,\ 2:-3\) |
| 24 | \(1:60,\ 2:-28,\ 3:-15,\ 6:7\) |
| 88 | \(1:180,\ 2:-84,\ 11:-15,\ 22:7\) |
| 288 | \(1:819,\ 2:-403,\ 3:-252,\ 6:124\) |

For example \(24=8\cdot3,\ 88=8\cdot11\), so \(\sigma(88)=3\sigma(24)\) and their two trailing norm weights agree, while the labels \(3,6\) change to \(11,22\). The old [220/820 null filter](aliquot_220_820_double_null_log_zeta_20261209.md) has a different transform and different coefficients, but both proofs obtain exact cancellation from an Euler-factor derivation rather than picking a row to cancel after the fact. The dyadic sign is a precise analogue of retaining parity in the [mod-19 transport](aliquot_mathieu_mod19_phase_and_integral_lift_20261209.md).

### All \(\ell+1\) consecutive directions, including the inverse ones

For a prime \(\ell\ne\operatorname{char}K\) the cyclic \(\ell\)-isogeny neighbors of a Tate \(q\)-curve are parametrized by \(q^\ell\) (quotient by \(\mu_\ell\)) and the \(\ell\) roots \(z\) of \(z^\ell=q\) (quotient by the other cyclic subgroups). The prime specialization gives
\[
\Delta(q^\ell)\prod_{z^\ell=q}\Delta(z)=(-1)^{\ell-1}\Delta(q)^{\ell+1}.
\]
Thus \(\Delta^2\) obeys an exact multiplicative mean-value law. For \(v\) a nonarchimedean valuation, \(v(\Delta(q))=v(q)\); the neighboring valuations are \(\ell\,v(q)\) once and \(v(q)/\ell\) exactly \(\ell\) times. Their mean is \(v(q)\). The mean of **log valuation multipliers** is instead \(-(\ell-1)\log(\ell)/(\ell+1)\); a mean conservation statement is not a bound along one chosen route.

For a stronger exact test, unfold the graph into named chains of cyclic \(\ell\)-isogenies, never taking the immediately dual leg. At radius \(r\ge1\) there are \((\ell+1)\ell^{r-1}\) chains. Every chain consists of \(j\) ascending steps followed by \(r-j\) descending steps: after a descent its dual is the unique ascent. The valuation multiplier is \(\ell^{2j-r}\), with multiplicities
\[
j=0:\ell^r,\quad
1\le j<r:(\ell-1)\ell^{r-j-1},\quad
j=r:1 .
\]
The total valuation is exactly the number of chains times the original valuation, even though one extremely large branch pays exactly the fraction \(\ell/(\ell+1)\) of that total. Likewise the product of \(\Delta^2\) on the named sphere is the root \(\Delta^2\) to the power \((\ell+1)\ell^{r-1}\): multiply the local mean-value law and cancel the dual incidences, or solve the sphere-product recurrence. Named chains are counted with multiplicity; no assumption that endpoints remain distinct on every modular quotient. This is an honest local determinant budget to require of a mixed-characteristic transport, and also a warning against upgrading averaged transport to uniform height control. For \(\ell=3\) the nonbacktracking growth is three children and one distinguished dual leg, exactly the *shape* of the old [Berggren charts](petersen_berggren_89_chambers_20261208/README.md), not an identification of those matrices.

## 2. The digits pick out a concrete torsion split

Let \(C_r(n)=\sum\) of the \(r\)-th powers of the decimal digits. The positive two-digit words with both digits nonzero and square report a power of 2 are exactly \(11,22,44,88\). Indeed divide the two digits by their largest common power of 2. If one is even and the other odd, the remaining square sum is odd and exceeds 1; if both are odd, the remaining sum is 2 mod 8 and must be 2, so both are 1. Conversely the equal dyadic pair \(2^j,2^j\) has \(C_r=2^{1+jr}\) for every \(r\). This gives \(88\mapsto(16,128,1024)\) for \(r=1,2,3\). The leading 2 in 288 adds precisely \((2,4,8)\) to this vector. Other exact links: \(C_3(24)=72=288/4\), \(288=24+3\cdot88\), \(288=2\cdot12^2=2\cdot9\cdot16\), the last being the [9–16–25 braid's lost cross term](9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md). These are three different operations on the same integer.

The mod-3 gate for cubing digits explains why the shared suffix is not a shared dynamical basin. \(C_3(n)\equiv n\bmod3\); all positive multiples of 3 reach 153 by reducing to the closed finite interval \([1,2916]\), then doing the exact check in the replay, as in the [two-step cube archive](digit_cube_ternary_gates_two_step_20261208/README.md). Thus 24 and 288 reach 153 whereas 88 reaches 370 through \(1024,73\). Starting from \(1,2,4\) gives respectively the fixed point 1, the fixed point 371 and the cycle \(133\to55\to250\to133\). No connection to elliptic traces is inferred from the basins themselves.

The arithmetic splice comes from the **plus-one chart**:
\[
24+1=5^2,\qquad 88+1=89,\qquad 288+1=17^2.
\]
The named shelf at 89 is the [golden decimal seam](petersen_berggren_89_chambers_20261208/README.md); here it becomes a genuinely nonsquare discriminant for the rational halving question. The minus-one shelf is \(23,3\cdot29,7\cdot41\); the 41 from the [aliquot comparison](aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md) is informative as a neighboring **different** chart, not a bad prime for all these curves.

## 3. Same rational traces, different named legs and unbounded integral discrepancy

For \(t>0\) put \(s=t+1\) and use the curves
\[
 E_t:y^2=x(x-1)(x+t),\qquad
 E'_t:y^2=x\big(x^2-2(t-1)x+s^2\big).
\]
They are 2-isogenous via quotient by \((0,0)\) on \(E_t\). For a direct check on \(y^2=x(x^2+Ax+B)\), the rational map with \(X=x+A+B/x\), \(Y=y(1-B/x^2)\) lands on \(Y^2=X(X^2-2AX+A^2-4B)\), and extends with kernel \(O,(0,0)\). Substitute \(A=t-1,B=-t\). Hence their rational Tate modules are isomorphic for every \(\ell\) and the Frobenius traces at every good prime agree. Even the full \(L\)-function (including bad Euler factors) agrees, by rational isogeny. This statement does not identify their integral \(\mathbb Z_2\)-modules.

**Integral torsion.** On \(E_t\) the three visible rational 2-torsion points have roots \(0,1,-t\). A root \(r\) can be halved exactly when its two differences from the other roots are rational squares, by the usual split cubic 2-descent criterion. Because \(t>0\), only root 1 can be halved, and exactly when \(s=m^2\). The halves have \(x=1\pm m\); for \(1+m\), \(y=\pm m(m+1)\). They cannot be halved again: \(1-m<0\) fails the square test, while \(1+m\) would require both \(m\) and \(m+1\) to be nonzero consecutive squares. Thus \(E_{24}\) and \(E_{288}\) have rational \(2\)-primary torsion \(C_2\times C_4\), and \(E_{88}\) has \(C_2\times C_2\). On \(E'_t\) the remaining quadratic has discriminant \(-16t\), so only one rational nonzero point of order 2. The point \((s,2s)\) has order 4.

There is an exact extra step: \(E'_t\) has rational order 8 **iff** \(s=m^2\) and \(m+1\) is a square. The unique 4-torsion \(x\)-coordinate is \(s\) (the other doubling candidate, \(-s\), has negative \(y^2\)). Setting the doubling coordinate \(x(2P)=s\) and writing \(x(P)=s z\) gives \((z-1)^4=16z^2/s\). For rational \(z\) this first forces \(s=m^2\); the two quadratics \((z-1)^2=\pm4z/m\) have discriminants \(16(1\pm m)/m^2\). Only the \(1+m\) branch is possible for \(m>1\), and a root there gives the rational \(y=(x^2-s^2)/(2m)\), by the same doubling equation. Thus all three displayed \(E'_t\) have 2-primary torsion \(C_4\), but e.g. \(t=8\) has an order-eight point \((3,12)\). This extends the [Mazur cusp / marked-rank inquiry](mazur_cusp_overlap_fueter_polya_boundary_20261209.md) with a checkable family, not a new classification of elliptic torsion.

**Integral boundary.** The displayed discriminants are \(16t^2s^2\) and \(-256t s^4\). At an odd prime dividing \(t\) or \(s\), their \(c_4\)'s are units: up to 16 the polynomials are \(t^2+t+1\) and \(t^2-14t+1\). Thus both equations are minimal there and the reduction is multiplicative, with conductor exponent one. The exact local table is:

| \(t\) | Odd prime | Minimal discriminant valuations \(E_t,E'_t\) |
|---:|---:|---|
| 24 | 3, 5 | \((2,1),(4,8)\) |
| 88 | 11, 89 | \((2,1),(2,4)\) |
| 288 | 3, 17 | \((4,2),(4,8)\) |

At \(p\mid s\) the reduction is split and the cyclic isogeny doubles the Tate valuation; it quotients by \(\mu_2\). At \(p\mid t\), after the unramified splitting extension if required, it halves the valuation and the kernel lies in the component direction. In split coordinates the former component map is multiplication by 2 from \(C_n\) to \(C_{2n}\), injective with cokernel \(C_2\); the latter is \(C_{2n}\to C_n\), reduction with kernel \(C_2\). Indeed quotient by the roots of unity sends \(z\mapsto z^2\), while quotient by the square-root-period subgroup keeps the coordinate and enlarges the period lattice. The same degree-2 map pays its index in different places. This aligns with the [directed determinant-budget work](aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md) and [same-output, different-port tournament witness](chanpak_even_odd_order_metagraph_20261209.md): same trace does not determine the labeled boundary map.

In fact for positive even \(t\) the **odd part** of the logarithmic minimal discriminant differs by \(2\log(t+1)-\log(t_{\rm odd})>\log(t+1)\), even though the rational realizations are the same in each pair. There is no uniformly bounded-additive-error recovery of this height from the rational systems or from the \(L\)-function alone. This is not an obstruction to an inequality using additional integral information. It isolates the information a height proof must import.

## 4. A repair for the nodal boundary, including the missing prime

For a split Tate curve at a place of residue characteristic \(p\), put \(n=v(q)\). For \(\ell\ne p\) the integral Tate extension \(0\to\mathbb Z_\ell(1)\to T_\ell E\to\mathbb Z_\ell\to0\) has tame inertia extension class given by \(n\) times the tame character, from the Kummer tower of \(q\). Equivalently the map between the two primitive integral lines has Smith factor \(n\) in \(\mathbb Z_\ell\), not just the rank-one nilpotent monodromy over \(\mathbb Q_\ell\). This recovers \(v_\ell(n)\). Running all \(\ell\ne p\) recovers exactly the prime-to-\(p\) part of \(n\).

It cannot recover \(v_p(n)\) in general: for instance \(E(q)\) and \(E(q^p)\) are related by the degree-\(p\) Tate isogeny, inducing isomorphisms of **all** prime-to-\(p\) integral Tate modules, while multiplying \(n\) by \(p\). This phenomenon also exists in equal characteristic \(p\), interpreted through relative Frobenius. Record the \(p\)-primary geometric component group, or equivalent integral semistable data determining it. Since that component group at a split node is \(C_n\), this one primary marker plus the Smith factors exactly recovers \(n\). For nonsplit multiplicative reduction make the harmless unramified split base change when measuring the geometric group. No absolute shtuka is constructed. One additional additive case is accessible without changing the comparison principle:


### Extending the same repair to tame potentially multiplicative reduction

Over a complete discretely valued field of odd residue characteristic \(p\), an elliptic curve with \(v(j)<0\) is a quadratic twist of the Tate curve attached to its \(j\)-invariant. Indeed the \(q\)-expansion of \(j\) has a formal inverse in \(j^{-1}\), and \(j\ne0,1728\), so curves with this \(j\) are classified by quadratic twists. Normalize the valuation on the original field and put \(n=v(q)=-v(j)>0\). Complete the square in the integral Tate equation (only 2 is inverted) to use \(y^2=x^3+Ax^2+Bx+C\). The Tate \(c_4,c_6\) are units. Under twisting the coefficients become \(DA,D^2B,D^3C\), so \(c_4,c_6,\Delta\) are multiplied by \(D^2,D^3,D^6\), respectively. This argument also works at residue characteristic 3; it does not divide by 3. Choose \(v(D)=0\) or 1 according as the quadratic character is unramified or ramified. In the first case \(c_4\) stays a unit; in the second it has valuation 2, still less than 4, which precludes a further integral discriminant reduction. Hence the exact budget is
\[
 v(\Delta_{\min})=n+6\,1_{\chi\ {\rm ramified}},\qquad
 f_{\rm conductor}=1+1_{\chi\ {\rm ramified}}.
\]
For the conductor, inertial unipotent monodromy has a one-dimensional invariant line before the twist; after a ramified quadratic twist it has no nonzero invariants. Both representations have zero Swan conductor here.

This gives a finite recipe: record the quadratic ramification bit, pass to the field that splits the Tate chart, reconstruct the geometric component index there by the Smith factors and its residue-primary part, and divide by the ramification index of the extension before adding the 6 correction. In the split and unramified cases there is no valuation rescaling. Quadratically twisting our pairs by the indicated prime gives additive counterexamples with the same rational realizations: at \(3\) and \(5\) for \(t=24\) the minimal valuations become \(8,7\) and \(10,14\), respectively; at \(89\) for \(t=88\) they become \(8,10\); at \(17\) for \(t=288\) they become \(10,14\). The method has not touched potentially good reduction, wild primes, or the infinite place.

The concrete formulation target for an arithmetic geometry is therefore two-layered: **rational trace transport** for the \(L\)-function questions, and **integral comparison of primitive monodromy lines with a residue-primary marker** for the nodal height questions. The Tate norm identity supplies a check of the full leg budget on a split local chart; the degree-\(p\) pair is a counterexample to any version that checks only prime-to-\(p\) data. A satisfactory global argument would additionally have to glue the integral legs, handle potentially good, wild, and infinite places, and prove a positivity or height inequality; declaring the objects or checking a local mean identity does not do that work.

## 5. How to use the longer conjecture list without changing quantifiers

* **Zeta and Langlands:** use known function-field Frobenius/weight theorems as a specification of the pure, polarized cohomological sector. For comparison, the [independently checked Dirichlet Lean proofs](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/) already address the Dirichlet case over the integers. They do not automatically give arbitrary Artin or motivic \(L\)-functions. Artin holomorphy, analytic continuation, and a zero bound are separate obligations. [Scholze's Gestalten notes](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf) and the [December lecture](https://math-events.uni-bonn.de/event/1865/?view=lecture) provide a geometric program, not by themselves these transfers.
* **abc, Szpiro, and effective heights:** first match integral discriminants with the above nodal test. Even polynomial abc in positive characteristic needs inseparability control: \(T^{p^r}+(1-T)^{p^r}=1\) has unbounded degrees but constant radical support. A claimed general transfer must state the height regime and exclusions before importing a derivative or intersection argument. A proof of a height inequality is distinct from any effective Mordell or subspace estimate derived using it.
* **Prime patterns, correlations, and short-interval statistics:** separate fixed \(q\), degree \(\to\infty\) from \(q\to\infty\), fixed degree. [Bary-Soroker's large-field theorem](https://arxiv.org/abs/1206.3930) and [Sawin–Shusterman's fixed-field twin-prime result with a field-size hypothesis](https://annals.math.princeton.edu/2022/196-2/p01) are different inputs. An integer analogue has to supply a uniform counting family, not just a trace object; likewise variance and statistics require estimates on multiple correlations.
* **Squarefree values and Diophantine problems:** [Poonen's function-field squarefree-value result](https://arxiv.org/abs/math/0203292) is a useful benchmark with its stated hypotheses. Local congruence checks or strong results for one polynomial do not imply uniform effectivity for Beal, Hall, or Pillai. Keep primitive and nonisotrivial assumptions visible where a positive-characteristic theorem needs them.
* **Ranks, torsion, class groups, inverse Galois, logic, dynamics and continued fractions:** specify what is fixed, which finite fields or extensions may vary, and whether an assertion is existence, a bound, or a distribution. None of these logical changes is supplied merely by an analogy of bases. For uniform torsion the explicit rational-vs-integral test above is a minimum sanity check; for H10 a transfer would have to preserve definability, not just rational-point counts.
* **Periods:** [Papanikolas's Carlitz logarithms theorem](https://arxiv.org/abs/math/0506078) is an actual motivic benchmark. To transfer algebraic independence one needs a relation between a period ring, the relevant Tannakian groups, and the evaluation map that does not collapse, not just identities among formal Euler factors. The Tate distribution identity is a small example of the difference between proved relations and a theorem asserting they are all the relations.

The December archive was already read in the [four-point checkpoint](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md); this session takes its supplied statements as targets for creative work, not as a specification of the missing definition. The strongest outcome here is the local repair with a concrete failure test on both sides of the function-field analogy. It is not a new proof of the items in that archive.
