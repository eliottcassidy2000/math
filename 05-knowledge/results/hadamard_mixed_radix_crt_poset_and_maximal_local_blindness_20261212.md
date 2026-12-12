# Mixed-radix integral gluing: an exact precedence graph

This extends [Euler's equal-width perfect cube](https://github.com/eliottcassidy2000/math/commit/28e99a23a81856a1b39a8bceb8750437aacc2d7e) and the seminar's [shared-time obstruction](https://github.com/eliottcassidy2000/math/commit/30c70271e37724558f75337db38f5c14949b2b00). The lengths below can be completely unequal.

Let d_i≥2, M=∏d_i. Map the box 0≤x_i<d_i to Z/M by Σ a_i x_i. It is a bijection **iff there is an order in which one can successively peel coordinates whose order modulo the current modulus equals their digit length**. The modulus starts at M and is divided by d_i each time i is peeled.

For necessity use the full primitive character of the current cyclic group. Uniformity forces one geometric sum Σ_{0≤x<d_i}exp(2πia_ix/M_current) to vanish, so the order divides d_i and is nontrivial. Injectivity along that axis gives order at least d_i. Its values then fill one subgroup. The other axes are a bijection after quotient by this subgroup: a collision in the quotient could be offset by two choices on the peeled axis. Repeat. Sufficiency is the reverse argument.

## Exact DAG test, not a search through all coordinate orders

At each p|M write e=v_p(M), t_i=v_p(d_i), and b_i=v_p(a_i), capped at e (with zero coefficients allowed). For the indices with t_i>0, the marked intervals [b_i,b_i+t_i) must partition [0,e). If they do not, the chart fails. They must be peeled in decreasing order of b_i. For a p-neutral index i (t_i=0), every positive interval with upper endpoint >b_i must precede i. There are no other p-constraints.

Indeed each step changes the remaining valuation R by subtracting t_i. Exact order at p requires b_i=R−t_i if t_i>0, and b_i≥R if t_i=0. These conditions are exactly the interval and precedence rules. Take the union of the precedence edges over the primes. Every admissible global order is a topological ordering of this graph, and a perfect chart exists if and only if it is acyclic and no interval test fails. Any simultaneously available peels have coprime digit lengths and commute. This is the literal Mac Lane-style coherence: commuting disjoint-prime choices can be made in either order, but a precedence cycle cannot be removed by rebracketing.

## Every directed obstruction occurs, even with all proper prime readouts perfect

Choose distinct primes p_i and d_i=p_i. Prescribe a_i to be 1 modulo p_i, and modulo another p_j set it equal to 1 if the desired directed graph has the edge j→i, or to 0 otherwise. CRT supplies the coefficients. The interval condition is automatic, and its precedence graph is exactly the prescribed graph. Taking a directed cycle on r indices therefore gives a global failure that disappears after restricting to any proper subset of the primes. More precisely, the projection of the **whole** box to any proper divisor is uniform: the corresponding digit subbox is bijective by acyclicity, and the omitted digits only translate that bijection. In Fourier terms, every nontrivial character of proper conductor sees zero, while every primitive character at full conductor has a nonzero product of geometric sums. The missing constraint is wholly mixed.

Example: (d_0,d_1,d_2)=(3,5,7), (a_0,a_1,a_2)=(85,91,36) modulo 105. Every proper-divisor projection is uniform. Globally there are 20 missed residues, 65 singleton fibers and 20 double fibers. For instance (0,4,2) and (1,0,1) both give residue 16. This is stronger than checking one-prime marginals, and it gives an arbitrarily long analog of the same-choice warning for nondividing sets and the same-time warning for discrete Lonely Runner. It is a finite integral gluing test, not an absolute shtuka.

A marked binary dependency table can be retained as the cross-arc block of two wings of a fixed-path tournament tiling. What matters in that representation is directed acyclicity of the table, not a sum of its Boolean entries.
