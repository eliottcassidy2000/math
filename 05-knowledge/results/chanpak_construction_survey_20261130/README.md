# Which Chan–Pak constructions can be combined?

The question is whether every positive odd integer other than 7 and 21 counts the directed Hamilton paths in some tournament. Asking for two prescribed counts to occur across a single reversed arc is stronger. This survey found a way to move the midpoint of such an arc while preserving its gain, its two receiver tournaments, the edited vertex pair, the order, and even the labelled Hamilton cycles. It also found an exact inverse for the receiver profiles. The two moves below give 17-vertex flips at 626,512 and 662,824. Both moves admit complete exclusions at the exponent-61 perfect number. The unrestricted one-arc target and the positive part of Chan–Pak remain open. [Chan–Pak, *Computational complexity of counting coincidences*](https://doi.org/10.1016/j.tcs.2024.114776) · [THM-1370, the two excluded heights](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

## Moving the same physical gain

**PROVED.** Take any two nonempty tournaments \(A,B\). Let \(a,c\) be their respective Hamilton-path counts and \(b,d\) their counts of ordered covers by two nonempty directed paths. There are two explicit placements of these modules among five further vertices. With one common labelling and the same arc reversal, both placements have signed half-gain
\[
                  g=a(c+d)-bc .
\]
They have the very same \(ac\) labelled directed Hamilton cycles, before and after the reversal. Their midpoints are
\[
\begin{aligned}
 M_1&=26ac+18bc+11ad+8bd,\\
 M_2&=38ac+21bc+14ad+8bd,\\
 M_2-M_1&=3(4ac+bc+ad)>0 .
\end{aligned}
\]
Thus a pair of actual Farey neighbours, \(b/a\) and \((c+d)/c\), determines a unit half-gain that survives the change in exterior arcs. The positive displacement specifies exactly how far the two endpoints move. It supplies two placements, with no implication that intermediate midpoints occur.

**Construction and proof.** For the first placement take the four-vertex transitive core and opposite flanks of the [two-flank inverse](FLANKS.md). Fill the low flank with \(A\) and the high flank with the ordered join of \(B\) followed by one singleton. An ordered join multiplies the number of ordered two-slot covers with empty slots allowed, so the singleton doubles that count while preserving \(H(B)\). The nonempty two-slot reading of the high flank becomes \(2c+2d\). Substitution in the four-core coefficients gives \(M_1,g\). For the second placement take the five old vertices of the [triangle switch](CYCLES.md) with the two contact sets specified there. Its compressed path counts give \(M_2,g\).

One can keep even the labels. In the numbering of the second placement give the four-core vertices the names \(1,3,0,2\), respectively, and give the added singleton the name 4. Both templates then have exactly the compressed Hamilton cycle
\[
                  A,\ 1,\ 3,\ B,\ 4,\ 0,\ 2,\ A .
\]
Here a module letter expands to any one of its Hamilton paths. The two coefficient proofs exclude cycles with a second visit. In both placements reverse \(1\to0\) to \(0\to1\). This proves literal equality of the cycle sets across all four graphs.

For \((a,b;c,d)=(91,1074;5,54)\) the determinant is \(91\cdot59-1074\cdot5=-1\). The same 17 labelled vertices support flips across **626,512** and **662,824**, keeping all **455** cycles. The exterior changes shift both endpoints by **36,312**. The four-core inverse gives precisely 18 ordinary classes on each side at the first midpoint within its arbitrary-module construction. This counts the distinct ways to realize the receiver profiles. [Explicit tournaments and multiplicity proof](FLANKS.md) · [Second certificate](CYCLES.md)

## One sixth of a two-arc correction

**PROVED, with a finite coefficient classification.** The same two midpoint laws can be obtained from contexts that differ only by reversing a directed two-edge path through vertex 1. The two constituent edits have opposite effects on the gain of the marked arc. Separately they change its half-gain by $+ac$ and $-ac$. Together they restore it. All eight graphs obtained by allowing the marked arc and these two auxiliary arcs to vary have exactly the same labelled Hamilton cycles. Among all $2^{13}=8192$ orientations of the remaining pairs on this seven-site quotient, with the directed cycle, the receiver sites and the marked pair fixed, exactly three contexts have both the prescribed gain polynomial for **every** receiver pair and that unique cycle at both ends. They give exactly $M_1$ and $M_2$. [Local switch and coefficient census](INTERPOLATE.md)

A consequence concerns every integer exponent $p\ge3$. Take $A=B$ transitive of width $u=p-2$ and put $x=2^u$. Then $a=c=1$, $b=d=x-2$ and $g=1$. The two available midpoints are $8x^2-3x$ and $8x^2+3x$. The target $E_p=8x^2-2x$ lies **exactly one sixth of the way between them**. At exponent 61 the needed upward displacement from the lower placement is $2^{59}$, while the available switch supplies $6\cdot2^{59}$. Specializing all 8,192 contexts directly at width 59, even allowing new Hamilton cycles and dropping the requirement that the gain formula hold at other widths, gives 25 unit flips at twelve distinct midpoints. The lower placement is the unique closest. Across all 16,384 endpoint readings, even without requiring a unit gain, neither target neighbour occurs. For all sufficiently large equal widths the same lower placement is again uniquely closest. Thus tailoring the exterior to this one receiver pair still leaves the $2^{59}$ gap.

There is also a local arithmetic distinction. The displacement $3(4ac+bc+ad)$ always preserves the midpoint modulo three. Equal transitive receivers give $M_1\equiv M_2\equiv2\pmod 3$ at every width, whereas $E_{61}\equiv1$. The nontransitive 91 and 5 receivers move both midpoints into phase 1 while retaining the unit gain. The exact inverse at $E_{61}$ still rejects them and every other receiver pair in these two placements.

**A third receiver.** Replace the common vertex 3 in the two nearby placements by an arbitrary tournament $S$, with $z=H(S)$ and $t$ ordered covers by two nonempty paths. Coefficient expansion gives the same half-gain and a positive midpoint separation:
$$
 g_S=z[a(c+d)-bc]+t a(2c+d),\qquad
 M_{2,S}-M_{1,S}=z(12ac+3bc+3ad)+t(6ac+3ad).
$$
All endpoints have the same $acz$ labelled Hamilton cycles. This implies an all-order obstruction to keeping a *previously chosen* unit receiver pair. If $|a(c+d)-bc|=1$ and $S$ has at least three vertices, then $t\ge (|S|-1)z$ by cutting a path, so $g_S\ge3z$. At order two one has $z=1,t=2$ and $g_S\ge3$. Maintaining unit gain after widening this site therefore requires choosing one of the other receivers again.

If $S$ is transitive of width $w$, selecting its width after fixing $A,B$ is exact:
$$
 2^w=1+\frac{g_S+c(a+b)}{a(2c+d)}.
$$
If all three modules are transitive of widths $u,v,w$, the half-gain is $2^v(2^w-1)-2^u+1$. Its only unit solutions are $w=1,u=v$ for positive gain, and $v=1,u=w+1$ for negative gain. For positive gain the odd factor $2^w-1$ must be one. For negative gain comparison modulo four first gives $v=1$, then the asserted equality. The second family has midpoints $32x^2-39x+12$ and $32x^2-27x+6$, where $x=2^w$. These formulas account for the infinite continuation of the 61/63 flip. [Three-receiver derivation](INTERPOLATE.md)

## Why the two inverse problems use the same quadratic field

Take \(x=(a,b)^t,y=(c,d)^t\). The bilinear gain matrix is \(G=\left(\begin{smallmatrix}1&1\\-1&0\end{smallmatrix}\right)\) and the midpoint matrices are
\[
 L_1=\begin{pmatrix}26&11\\18&8\end{pmatrix},\qquad
 L_2=\begin{pmatrix}38&14\\21&8\end{pmatrix}.
\]
In both cases \(\det(L_i-tG)=t^2-t+10\), whose discriminant is \(-39\). The equality also has an integral explanation. Reflect the cover counts by \(S(a,b)=(a,-3a-b)\) and \(T(c,d)=(c,-5c-d)\). Matrix multiplication gives
\[
       S^t L_1 T=L_2-G,\qquad S^t G T=-G.
\]
The induced change of readings \((M,g)\mapsto(M-g,-g)\) preserves \(M^2-Mg+10g^2\). The reflections explain the agreement of the algebraic selectors. They send positive-path profiles outside the cone of actual cover counts. The two positive placements above give the physical correspondence. [Bhargava’s determinant construction on integral cubes](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n1-p03.pdf)

At \(E_{61}=2^{60}(2^{61}-1)\), divisors of \(E_{61}^2\mp E_{61}+10\) enumerate all candidate input profiles. With an arbitrary high flank, even without the compulsory singleton, the first host leaves a single arithmetic candidate. Its proposed low module has too few two-path covers to contain two vertices. The second host leaves a single candidate of the opposite sign, which demands an even Hamilton-path count. This identifies the extra condition that a congruence calculation misses. A selected profile has to be the path and cover counts of one actual tournament. [First inversion](FLANKS.md) · [Second inversion](CYCLES.md)

## What changes when the ordinary core grows?

**Arbitrary receivers, fixed gain law.** Searching the entire opposite-flank library on at most six ordinary vertices, up to reversing the sign or exchanging the flanks, gives five distinct midpoint polynomials with the same prescribed gain as the four-core construction. The same profile pair $(91,628;5,64)$ places unit flips at **591,564**, **626,512**, **4,764,274**, **5,010,734**, and **13,989,758**. All five fixed geometries exclude $E_{61}$ for arbitrary receiver tournaments. Four inverses use positive definite forms and one uses an indefinite form. In the indefinite case the tournament inequalities restrict each orbit of a real quadratic unit to a finite interval. [Context census](ARITH-phase.md) · [Four additional inverse certificates](EXTRA.md)

**Transitive receivers, arbitrary core through size seven.** With at most six ordinary vertices the number of exact unit midpoints through $X$ is $(93/2)\log_2 X+O(1)$. A seven-vertex core is the first to attain $\Theta((\log X)^2)$: a single physical flip can preserve gain two at every pair of widths while its midpoint depends on both. Seven ordinary vertices also suffice for a flip across 104,896, which agrees with $E_{61}$ modulo 10,080. With these transitive receivers the unique closest midpoint to $E_p$ is still $E_p-2^{p-2}$ for **every integer $p\ge9$**. At exponent 61 neither prescribed endpoint occurs individually among any of the 22,119 endpoint polynomials with any positive widths. The change at seven thus increases simultaneous modular reach and the number of integer midpoints without closing that square-root gap. [Construction, inverse and census](ARITH-phase.md)

## Inheritance map

The closest mechanism was the two-run port expansion. The hostile example was the residue-compatible pair 7 and 9. The near miss was the transitive two-flank flip centered at \(E_p-2^{p-2}\). The underused information was the ordered cover of a receiver after a spanning path visits it twice. Five objects organize the survey: the two endpoints, the ordered covers inside a module, the actual labelled cycles, the rooted isomorphism class, and the integer midpoint. Each row identifies something one can carry from one session into another and something the transfer discards.

| Earlier connection | Operation or quantity that transfers | Decisive test or extension |
|---|---|---|
| [Fibonacci words and profinite automata](../chanpak_profinite_automata_20261122/PROFINITE-TAPE.md) with [Farey bracketing](../chanpak_decimal_kernel_20261122/CUBE-ROOT-PHASE.md) | A physical word can fix congruences while another parameter controls the distance to the target. | The pair 7,9 passes arbitrary modular precision in the word construction. Exact inversion must retain the integer size of the receiver. |
| [Berggren receivers](../chanpak_decimal_kernel_20261122/BERGGREN-RECEIVERS.md) with the [divisor lift](../chanpak_berggren_divisor_twins_20261123/SQUARE-GAP-LIFT.md) | An inverse enumerates the two arms through divisors of a target-dependent integer. | The norm here turns that idea into a finite list at any prescribed midpoint. Cutting paths supplies a physical rejection after the factorization. |
| [Hidden flips on a four-block square](../chanpak_arc_fiber_grammar_20261122/HIDDEN-FLIP.md) with the [opposite-port construction](../seven_path_fifteen_choices_20261130/PORTS.md) | Keep the two-slot reading beside the ordinary height when checking a Farey determinant. | The four-block square's even second coordinates block almost every unit. A singleton inside an asymmetric flank changes the determinant and permits the 91 and 5 receiver pair. |
| [Three-visit triangle switch](../three_visit_triangle_switch_20261117/README.md) with [Euler gluing](../chanpak_matching_folds_branching_20261122/EULER-GLUING.md) | Collapse each run of a module to a slot and remember their order. | Two old three-height constructions now meet at the same physical middle. Reversing both disjoint arcs contributes the mixed path difference \(-3(2a+b)\) for a single receiver \((a,b)\). The fourth corner recovers information discarded by the two single flips. |
| [Shared directed square and subset sums](../pfaffian_pentagon_boundary_20261129/PORTS.md) with the [reflected-word selector](../chanpak_reflected_converse_20261129/SELECTOR.md) | Compare the gain of a marked arc under two auxiliary reversals through its endpoint. | Equal and opposite corrections now come from two specified exterior arcs. Their residual midpoint shift is explicit, and an eight-corner calculation tracks all labelled Hamilton cycles. |
| [Moore pentagon packing](../moore_chanpak_pentagon_packing_20261128/README.md) with [Hamiltonian-path viewpoints](../seven_path_fifteen_choices_20261130/FIBERS.md) | Retain the cycle or marked packing before summing over it. | Fixing every Hamilton cycle across the four new endpoints still allows a shift of 36,312 paths. The directed spanning cycles and the full odd-cycle packing polynomial measure different things. |
| [Pollock parity cubes](../pollock_chanpak_literal_parity_cube_20261126/README.md) with the [wedge compatibility census](../nine_wedge_cube_e61_20261129/README.md) | The mixed finite difference at the fourth or eighth corner detects interaction between marked edits. | Disjointness alone permits a nonzero interaction. The explicit \(-3(2a+b)\) gives its value over every receiver in this square, including nontransitive receivers. |
| [Metagraph paths from the transitive gate](../metagraph_gate_journey_exponential_shell_20261130/README.md) with [recursive Moore encodings](../moore_recursive_tournament_encodings_20261130/README.md) | A labelled path reversal records which vertex loses one unit of outdegree and which gains one. Internal degrees stay fixed. A folded chart needs enough labels or signs to reconstruct that move. | The midpoint trade reverses a two-edge path. Its internal vertex keeps its degree, yet the number of spanning paths moves by an explicit amount. This supplies a local marked operation to compare against the metagraph’s spanning-path reversal. |
| [Paley orbit quotients](../crossed_paley_fibre_lift_20261130/README.md) with the [ordered-component grammar](../chanpak_minimal_core_grammar_20261122/README.md) | A rooted class has a unique strong root component, with an ordered factor on either side. | The Paley quotient has exactly \(2(n-7)\) rooted ordinary readers at order \(n\ge8\). The carousel quotient agrees with one host at two transitive widths and with no host at three. [Classification](FIBER.md) |
| [Matching guard at a root](../presentation_to_path_matching_guard_20261130/README.md) with [Stirling slot coordinates](../chanpak_matching_folds_branching_20261122/EULER-GLUING.md) | Evaluate a candidate identity on transitive payload widths. Its coefficients count ordered nonempty path covers. | Agreement with a virtual \(k\)-slot formula at any \(k+1\) distinct positive widths certifies it for every payload, by a positive lattice-path determinant. [Interpolation theorem](FIBER.md) |
| [Mirror norm sheets](../chanpak_tangent_survey_20261115/MIRROR_NORMS.md) with [planar two-contact folds](../chanpak_hadwiger_planar_folds_20261122/CONTACT-FOLDS.md) | Retain both output coordinates and the physical input domain when inverting a quadratic map. | For these two contexts the determinant pencil gives the same field and there is an explicit integral reflection. Its negative cover counts explain why arithmetic equivalence alone supplies no tournament. |
| [Mirimanoff branch lifts](../chanpak_mirimanoff_unit_lifts_20261122/PRIME-LIFTS.md) with [all-prime guarded words](../chanpak_fork_curvature_20261123/ALL-PRIME-WORDS.md) | Carry a vector of path-cover residues along one executable word. | The two transitive widths on cores of at most six miss the target residue modulo 252 even though its three pairwise prime-power tests pass. A larger word grammar changes what can be selected simultaneously. [Exact residue comparison](ARITH-phase.md) |
| [Square-sum windows and shifted holes](../chanpak_tiling_viewpoint_20261123/SQUARE-WINDOW-CRT.md) with [Heegner target inverses](../chanpak_heegner_selector_20261122/INVERSE.md) | A prescribed external integer is a test input. The witness must consist of an actual pair of tournaments sharing an edit. | The earlier 33,506 and 33,512 crossings, and the two above, supply positive controls for different inverses. Translating labels by two also translates the join law. |
| [Collatz cylinders](../chanpak_farey_two_three_clocks_20261122/COLLATZ-MAHLER.md) with [sparse-digit rigidity](../chanpak_mills_sparse_digit_rigidity_20261128/README.md) | Keep the actual binary word and the correlations between distant digit positions. | For transitive flanks and ordinary cores through size six, the binary language of all exact flip midpoints is context-free and nonregular. It has \((93/2)\log_2 X+O(1)\) distinct values through \(X\). [Counting and automaton proofs](ARITH-phase.md) |

## Which extension has leverage?

An exterior produces a *gain polynomial* and a *midpoint polynomial* in the ordered cover counts. Search for equality of the first polynomial across genuinely different exteriors, then vary the second on the **same** receivers. The common-cycle labelling above controls exactly what moves. For a fixed rooted host and a proposed bounded-slot formula, finitely many transitive-width tests certify the identity for arbitrary payloads. The norm inverse then tests an exact target before any search over tournament isomorphism classes. The open step for \(E_{61}\) is to find an exterior whose integer inverse selects physically realizable profiles. For Chan–Pak one also needs a construction or a coverage argument quantified over all admissible odd targets.
