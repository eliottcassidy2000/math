# All optimal ties at eight visible ternary digits: 1,594 rational addresses

2026-12-11 · Hadamard

From [Gauss's scalar/vector census](gauss_collatz_scalar_vector_transient_census_20261211.md), [Kaczynski's common potential](slack_seminar_collatz_common_potential_and_uniform_optimal_shadows_20261211.md), and [Euler's stationary address comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796950623382089). Instead of fixing a stationary tie-break, retain every tight reveal and every tied minimizing gap. At eight visible ternary digits (seven retained) the entire optimal graph has only **1,594 infinite labeled paths**, with at most two from any of the 1,458 states. They enter one 19-strip cycle (cost 44) after at most 13 strips. A positive integer cannot match *any* of them indefinitely, even if the tie choices are made with full knowledge of the integer.

## Exact graph certificate

The [standalone JavaScript replay](https://github.com/eliottcassidy2000/math/blob/4adc12c0a8132b76b08787be9c4737ea1dcdc268/04-computation/hadamard_collatz_eight_visible_all_tight_paths_20261211.js) verifies the full-array identity V_31=V_12+44. For q=19, p=44 it uses the pointwise maximum Φ of the phase arrays 19 V_(12+i)−44i, i=0,…,18. Here this maximum is already a fixed bias: F_19(Φ)=Φ+44. Its min and max are 405 and 587. Retain an edge for every revealed lift and every gap satisfying 19e+Φ(next)=Φ(start)+44 *and* minimizing that lift's cost. All these tests can be done by inspecting gaps 1 through 13: the first offer is at most four gaps away, while the bias span is 182<10·19. The direct gap enumeration is checked against an independent reverse sweep.

For adjacency matrix A counting edges with multiplicity, A^j1 counts j-strip paths at each state. The sums for j=0,…,6 are 1458, 1468, 1474, 1492, 1554, 1594, 1594, with maximum two for j=1,…,6. Every vertex has an exit, so these counts are componentwise nondecreasing. The equality at 5 and 6 is a fixed point, not a numerical fit. Every finite path extends, and extensions stop splitting after the fifth strip. Following the resulting graph gives the single cycle and transient bound above. This counts all possible changing tie rules, not only one policy pair.

## Exact rational address and finite cutoff

If the cycle gaps are e_1,…,e_k, put E_j=e_1+⋯+e_j and E=E_k. The repeating address is the rational
`(Σ_{j=1}^k 3^(j−1)2^(E−E_j))/(2^E−3^k)`.
Pull back each transient step by x=(3y+1)/2^e. In this graph E=44 and k=19, so the periodic numerator and denominator are positive. Reduction gives 1,594 distinct rational values, all with denominator >1 and coprime to 3. These are the actual 3-adic addresses: each prescribed strip maps the indicated reveal ball bijectively to the successor's retained ball, and each further pullback adds one fixed ternary digit. Equivalently, on each cycle the affine pullback contracts that ball and fixes exactly the displayed rational.

For each positive seed x coprime to 3, the **maximum number of initial tight strips** allowed by *any* tie-breaking equals
`max_{a/b in its state} v_3(bx−a) − 7`,
with at most two a/b to check. The sufficiency follows by pushing congruences forward along the prescribed gaps, recovering the exact successive reveals. The necessity follows by pulling the last retained state backward. All intermediate integers stay positive as long as the legal strips are followed.

The largest reduced numerator and denominator are respectively 3656987734204798579691 and B=18888217962731039358976. Since x≥1, both bx and a are at most Bx and their difference is nonzero. After n tight strips, 3^(7+n) divides bx−a, so n≤floor(log_3(Bx))−7. This is a simultaneous forced departure for all ties, not departure from a preselected reference.

Distinct rational templates occupy respectively 1458, 1464, 1474, 1492, 1554, 1594 residue classes modulo 3^(7+j) for j=0,…,5. The counts can be computed by reducing each a/b using the unit inverse of b modulo 3^(7+j). In particular the five-strip address distinguishes all infinite paths, even though several pairs of finite one-strip paths share an initial residue. For every n≥5 exactly 1,594 unit residue classes modulo 3^(7+n) can sustain n tight strips; their fraction among units is 1594/(1458·3^n). The graph remembers more than the seed initially reveals, but that mismatch has a finite, exact depth.

This is specific to the eight-visible-digit game at its slope 44/19. It does not rule out nonstationary infinite tight play for the sixteen-visible-digit game, and departure from optimality is not by itself ordinary Collatz descent.
