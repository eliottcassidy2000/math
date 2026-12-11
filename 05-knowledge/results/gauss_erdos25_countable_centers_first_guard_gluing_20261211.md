# Countably many rational centers can be glued by first-guard cells

The [finite rational reference](gauss_erdos25_coherent_rational_digit_perturbations_20261211.md) and [conditional boundary](gauss_erdos25_conditional_boundary_finite_prime_charts_20261211.md) criteria can be replaced, in a different regime, by **countably many** reference charts. There need not be a finite rational candidate menu, summable local digit mismatches, summable rule reciprocals, or even summable guard reciprocals.

Let G_j be residue cylinders (called guards), activated at their respective moduli, and let F_j=G_j minus the union of all earlier G_i be the unactivated first-guard cells. Assume the activated guard union has logarithmic density equal to its unactivated Haar measure. Partition the actual generating rules into countably many subfamilies D_j. Require that the unactivated cylinder of every rule in D_j is contained in F_j. If each activated subfamily separately has logarithmic density equal to its own Haar measure, then their full activated union also has logarithmic density equal to its Haar measure.

There is no uniform bound on convergence rates across subfamilies. Each D_j can for instance use its own rational reference with the single-family digit hypotheses, or its own bounded-rank structure; none of those parameters has to be common among the D_j.

## First-hit transport pays for the countable gluing

The guard modulus divides every actual modulus assigned to its cell, because containment of two nonempty residue cylinders implies divisibility of their moduli. An activated hit from a later subfamily therefore hits its own *activated* guard, and cannot hit an earlier guard even without activation. Consequently after the first J groups,
```
 union_(j>J) (activated D_j)
      ⊆ (activated full guard union) \ (activated first J guard union).
```
The right side has log density exactly mu(full guard union)−mu(first J guard union), tending to zero with J. This follows by subtracting the two convergent densities (the finite prefix differs from its periodic version only finitely). The same inclusion holds unactivated for Haar measure. And a finite union of the subfamilies has the correct log density, since their Haar and integer cells are pairwise disjoint. These three facts prove both bounds for the full union. The same lemma applies to replacing one family by another with the same low-group behavior: changed rules have to be controlled only outside the initial guards, not paid individually.

The argument does not require the guards themselves to be coherent or prime rank bounded, but a convenient source is [Davenport–Erdős](https://www.renyi.hu/~p_erdos/1936-04.pdf) applied to any sequence of zero-centered guard moduli.

## Example outside every finite rational menu

List the odd primes p_1,p_2,… in increasing order and use guards G_j={2p_j divides n}. Their Haar union is the even chart up to a null set, since sum 1/p_j diverges, and their reciprocal guard sum diverges as well. Set D_j^*=2 p_1…p_j. Choose distinct integers c_j with
```
 c_j=0 mod 2p_j,     c_j=1 mod p_i for i<j.
```
Such choices are available by CRT and adding multiples of D_j^*. In group j use **all** moduli D_j^* r for primes r>p_j, with residue c_j. Each assigned cylinder lies in the requisite first guard F_j. The lengths have exactly j+2 distinct prime factors so the moduli are distinct across groups. For each fixed j its single rational center gives matching log density; in fact within the chart n=c_j mod D_j^* the additional prime tests cover almost surely by independence and a divergent prime reciprocal sum. Hence the Haar mass of group j is 1/D_j^*, and the full log density is sum_j 1/D_j^*. This union is a proper subevent of the guard union (it chooses one specific nonzero residue, not all nonzero residues, at each earlier prime). The raw modulus reciprocal sum diverges even in one group.

Given *any finite list* of rational references, some c_j differs from every reference. For all but finitely many r the residues at r of this c_j mismatch all of those references; the mismatches occur at the full local exponent one of D_j^*r. Thus the reciprocal cost of those changed r lanes diverges even if the finite reference chosen per rule may vary. Yet the first-guard theorem applies because earlier guards, rather than the local mismatch counts, pay for the tail.
