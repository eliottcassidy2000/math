# Exact score is W[1]-hard in the number of fiber sizes, even on forests

[Euler’s alphabet-register decoder](https://github.com/eliottcassidy2000/each-problem/blob/114ec6aeda912eca873ad6a634e5b45ea1b61771/erdos-600/unit-score-exact-few-fiber-sizes.md) is polynomial for each fixed alphabet and core width, with exponent linear in the alphabet size. That dependence cannot in general be transferred to a prefactor: exact score on compact actual cap-one lifts is **W[1]-hard in the distinct-size parameter t**, even when the eligible graph is a disjoint union of stars. A parsimonious reduction from multicolored k-Clique uses at most **3k+7 sizes** and F(k)·N^O(1) description length. In particular an f(t)·N^o(t) algorithm would contradict the [standard Clique exponent lower bound of Chen–Huang–Kanj–Xia](https://www.sciencedirect.com/science/article/pii/S0022000006000675), under its stated assumption.

The proof first uses a few low-dimensional signed count constraints, then realizes each coefficient by repeated neighbors of a shared physical size. Binary-sized fibers themselves are not the source of the hardness if their alphabet is fixed.

## A linear number of exact registers for the clique

Use one variable x_j∈{−1,0,1} for each candidate vertex and each candidate edge between different colors. Write a deficit u_j=1−x_j∈{0,1,2}. Give vertex candidates within each color distinct positive integer labels id(v)≤N. All constraints below have nonnegative integer coefficients and are ultimately rewritten in the variables x_j using u_j=1−x_j.

1. **Select one vertex per color.** Require total vertex deficit k. In a second register weight the vertices in color c by (k+1)^c, and require the sum of these k powers. Since every color deficit is at most k from the first register, these are carry-free digits: exactly one vertex in each color has deficit one.
2. **Mark incident edges by counts and two moments.** For each color c require the sum of incident edge deficits to be k−1. Require their first and second moments in the endpoint labels to equal (k−1) times the corresponding moments of the chosen vertex. These are nonnegative-coefficient equations: for moment j=1,2, give vertex candidates in c coefficient (k−1)(N^j−id(v)^j) and incident edge candidates coefficient id(endpoint)^j, with target (k−1)N^j. The count plus the two moments give Σ u_e(id(endpoint)−id(chosen))²=0. As the deficits are nonnegative, every positive-deficit edge really joins its two chosen endpoints.
3. **Use each color pair once.** Index the unordered color pairs by j. Weight their edge candidates by 3^j in one register, and target the sum of these powers. After step 2 each pair has at most one available edge (the input is simple), and its possible deficit is 0,1 or 2. Thus the base-three read cannot carry and demands exactly one edge with deficit one per pair.

There are d=3k+3 registers. All coefficients are bounded by a function of k times N²; in particular the positional pair register is exponential only in k. The solutions are in bijection with the multicolored cliques. The total deficit is k+binom(k,2), so the sum of all signs x_j is the known integer Q=M−k−binom(k,2), where M is the number of candidate variables. If M is smaller than the required deficit for a valid clique, return a fixed NO instance. Write the d equations in signs as Σ_j a_ij x_j=T_i.

## Realize the registers with a constant number of kinds of stars

Use a radix B to be chosen larger than all possible digit discrepancies. For each candidate j make a movable center of size B^(d+1). Give it a_ij private leaves of size B^i−1 for each i=1,…,d. Complete each center–leaf edge with its own private size-one page vertex. There are A=Σ_ij a_ij such ordinary leaves. A center's weighted degree is exactly Σ_i a_ij B^i; each ordinary leaf has degree B^(d+1)+1. The eligible graph so far is a disjoint union of stars.

Add R=A+Q disjoint reservoir stars, each with a center of size B^(d+2)−1 and two leaves of size B^(d+3)−1, again using a private size-one page for each edge. Their actual weighted degrees are 2B^(d+3) at the center and B^(d+2) at either leaf. The whole base is cap one, every eligible vertex has size at least two, and every unit resize preserves the lifted page bound at the next cap.

Prescribe the gain

    (A+Σ_i T_i−2R)
      + Σ_i B^i T_i
      + A B^(d+1) − 2R B^(d+2) + 2R B^(d+3).

Take B greater than 100(1+M+A+R+Σ_i|T_i|). The low-order signed contributions are bounded by two per edge or leaf, and each displayed digit discrepancy has magnitude strictly below B. Reducing the difference of actual and prescribed gains modulo B, and dividing repeatedly, therefore enforces each digit equality separately. The three top digits force every ordinary leaf to +1, every reservoir leaf to −1, and every reservoir center to +1. The middle d digits impose the original register equations on the candidate centers. Then the low digit holds automatically: the ordinary leaf unit terms add A, the ordinary edge products add Σ_i T_i, and the reservoir edge products add −2R. Balance is automatic too, because the ordinary sites contribute A+Q and each reservoir contributes −1. Conversely any satisfying score forces precisely these same signs and register conditions. Thus every clique has exactly one balanced lift move at the prescribed score.

Only the size-one pages, d ordinary leaf sizes, the candidate center size, and the two reservoir sizes are used: t≤d+4=3k+7. The helper count and radix bit length are F(k)·N^O(1); encoding the actual base and binary sizes takes that much time and space. This proves an FPT parsimonious reduction from multicolored Clique, whose decision hardness follows from ordinary k-Clique by taking one color copy of every old vertex and joining across colors when the old vertices are adjacent. The linear t bound transfers the Clique exponent lower-bound hypothesis; a polynomial-time width-independent exponent in n with all t dependence in a prefactor would imply an FPT algorithm for Clique.

## Archive transfers

- [AP square-sum audit](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/04-computation/experiments/ap_square_pythagorean_20261019_audit.py) uses a squared relation together with a linear one. Here the count, first moment and second moment collapse a nonnegative variance and force all endpoints to match.
- [Erased dyadic digits and borrow caps](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/05-knowledge/results/heraclitus_dyadic_erasure_prime_exponent_cap_zero_sum_digits_20261211.md) retain the specific digit before suppressing the rest of the register. Here the pair read is compressed only *after* variance limits every pair to one possible edge.
- [Port Gram and Pell reciprocity](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/05-knowledge/results/port_gram_tournament_pell_reciprocity_20261209.md) distinguishes pair information from a scalar trace. Here the endpoint consistency is retained in separate color moments before the physical gain packs them into its radix.

This concerns a remote exact score in compact lifts, not approximate threshold counting and not the unrestricted Erdős #600 gap.
