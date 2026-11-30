# Can the three-copy seed acquire a fourth copy over a rational parameter?

**PROVED with a finite-exact local input.** Every degree-two rational change of variable preserves rank exactly three for
\[
           y^2=x^3-36D(t)^2x,\qquad D(t)=t^{12}-33t^8-33t^4+1 .
\]
All split and conjugate branch pairs and all rational scalars are covered. This resolves the quadratic question left open in the [previous three-copy study](../hopf_pullback_socket_metagraph_20261130/PULLBACK.md). A fourth copy over a higher-degree rational parameter remains **OPEN** for this seed. The [known four-copy construction on a genus-seven base](../hopf_pullback_socket_metagraph_20261130/HOPF.md) still supplies a positive control when the rational-base requirement is relaxed.

Two non-Galois cubics now realize four independent copies on a compact-type limiting curve. One family also splits all six marked branch points on smooth members. A specialization argument excludes a fourth smooth copy at the imposed collision primes. [Cubic constructions and lifting obstruction](../cubic_ogg_cycle_ports_20261130/README.md)

### Why moving the branches cannot work in degree two

A new factor must give a map from the complementary genus-six curve to the same elliptic target. At 53 a direct calculation tests **all 2,809 separated branch divisors** and their two unit squareclasses, including the six overlapping divisors on the correct normalizations. None works. Collision produces a single node whose normalization is the old genus-five curve after extending the residue field. A rational elliptic quotient can be chosen to specialize separably. Every special map from the normalization to the target lifts back to the old curve. Comparing a hypothetical new degree-\(d\) map with that lift gives a nonzero binary form of degree at most \(2d\). The twelve fixed branch points and the repeated roots in the four fibers above elliptic 2-torsion force at least \(2d+1\) zeros. The proof handles every map degree, independent of the branch height. The same result excludes a rational biquadratic Galois change by decomposing into its three quadratic characters. [Complete proof](QUADRATIC.md) · [Direct local certificate](prime53.gp)

### Actual branch pairs and independent checks

| Construction | Outcome |
|---|---|
| Distinct rational branch points | Eleven necessary collision primes. All 10,201 pairs built to satisfy them and two additional smooth elliptic-factor tests fail another geometric test. [Pairs, parametrization and residues](SIEVE.md) |
| Conjugate branches with rational parameter | Eight primes must divide the primitive discriminant. All 2,601 designed conics over the branch field \(\mathbb Q(\sqrt2)\) fail another geometric test. [Classifications and exact tests](DIVISOR.md) |
| Fixed map degrees at 5 | Degree six fails when the rational Galois orbits are kept. At degree eight there are 84 marked local candidates; 60 fail modulo 25, and the others force an unsplit pole of even multiplicity. [Small-degree census](LEVEL.md) · [Explicit local lift](LIFT.md) · [Full degree-eight test](HENSEL.md) |
| The four degeneracy maps at level 88 | The old three have pairing determinant 400. The fourth has squared norm 5 after projection off the first three. The target here is \(X_0(11)\). [Pairing and pullback criterion](LEVEL.md) |
| Cubic covers constructed from three labels | The marked Keller orbit gives a cyclic cubic quotient; new ranks on this quotient come in pairs. The cyclic and non-Galois cubic searches each give 600 exact rank-three examples; a non-Galois cubic allows a gain of one. [Equations and finite results](CUBIC.md) |

### Three comparisons with measurable consequences

On the Keller fiber in the question, the three first coordinates are \(s,0,-s\). The period-three polynomial rotates their normalized labels \(5,-1,-7\). A good-reduction rational three-cycle remains distinct at 5 and 53. Scaling the labels can force both collisions, and all three pairs at scale 265 already fail at 11. In contrast, in a putative degree-57 Moore graph with an order-three automorphism, a three-element orbit has a common fixed neighbor or alternates with a second orbit on an induced hexagon. The actual Petersen graph verifies both configurations. [Cycle, collision and conditional Moore calculation](DYNAMICS.md)

A common shortcut Collatz itinerary preserves the valuations of a branch determinant at all eleven forced primes. Modulo 48 prescribes four parity decisions; the accelerated step needs its halving count to continue. The Neményi isothermal-net construction supplies a different observable: two traces of the amplitude on the quadratic branch algebra and two vertical measurements give determinant equal to the branch discriminant. At a double root the missing coordinate is its first derivative. This gives an exact arithmetic interpretation of what is lost in the stress measurements. [Measurement matrix and synchronized clocks](PROBES.md) · [Physical hypotheses and periods](LEVEL.md)

Scripts next to each proof use Python with SymPy and PARI/GP. [Replay commands and representative outputs](receipt.txt)
