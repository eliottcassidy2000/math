# Three reciprocal pairs can make a shared clock NP-complete

**Status: PROVED** in the binary-encoded abstract exponent-clock model. This is not a hardness claim for fixed-multiplier prime-power input or for Lonely Runner.

The [one-trace decoder](riemann_affine_trace_signed_clock_20261210.md) reduces one local trace to one reciprocal exponent pair, and checks a signed graph in polynomial time. Here a window at coordinate i is a union of at most three such pairs: the input consists of a positive period D_i and up to three representatives r so that the permitted residues are ±r mod D_i. The question is whether one integer t hits all windows.

**Theorem.** This decision problem is NP-complete even if all periods are odd and their nontrivial pairwise overlaps form a bipartite graph. One side uses only one reciprocal pair; the other uses at most three. Moreover, the reduction preserves the exact number of solutions when counting t modulo the lcm and counting assignments of variables that occur.

## Arithmetic encoding

Use the not-all-equal colorability problem for sets of at most three elements, problem NP2 of [Schaefer, 1978, The Complexity of Satisfiability Problems](https://www.khoury.northeastern.edu/home/lieber/courses/csg260/f06/materials/papers/max-sat/p216-schaefer.pdf), whose hardness follows from his dichotomy. A singleton or empty set can be mapped straight to a fixed impossible clock instance (windows ±0 and ±1 of period 3); a set of size two just uses the two opposite-color assignments. Remove variables that never occur before counting.

Give each variable–clause incidence e a private odd modulus M_e>2, pairwise coprime. This needs neither prime finding nor a factoring oracle: with B=(E+2)! for E incidences, take M_e=1+eB for e=1,...,E. A common divisor of M_e and M_f is coprime to B and divides f-e, hence is 1. All bit lengths are polynomial in E.

A variable's period is the product of its incident moduli. Its allowed residues are ±1 modulo that entire product. Thus every incidence of that variable sees the same sign, and conversely either sign is allowed.

A clause's period is the product of the moduli for its member incidences. Prescribe all nonconstant sign patterns across these moduli. There are six at a triple, paired by simultaneous reversal into exactly three reciprocal pairs; at a pair there are two patterns and one reciprocal pair. Compute each representative using ordinary CRT over the incident moduli. No two coordinates on the same side share a modulus, and a variable and clause overlap only across their incidence.

If a common time t exists, its variable signs give a coloring. The clause windows rule out just the monochromatic clauses. Conversely a coloring assigns a unique sign to each incidence, and the private moduli are coprime, so CRT gives exactly one time modulo their product. That product is also the lcm of all periods; the construction is a bijection on solutions. Membership in NP follows by giving a single time represented between zero and the lcm minus one, with polynomial bit length, and checking its residues.

## Small control and boundary

On the single clause with private moduli 5, 7, 11, take the three variable windows ±1 and the clause window modulo 385. Its three pair representatives can be chosen as 309, 111, 351: they give signs (-,+,+), (+,-,+), (+,+,-), respectively. Thus there are six allowed times mod 385, one per nonconstant coloring and not merely three per choice of pair without orientation.

The result does not resolve the two-pair case. One trace is easy in this representation even when the graph is dense, whereas a bipartite overlap graph alone does not make three traces easy. The input here gives effective exponent periods and witnesses directly. A reduction to explicit rational multipliers and specified prime-power moduli would additionally have to realize those periods and supply the corresponding trace residues within the required complexity budget.
