# Independent 13- and 23-adic lift depths in Chan–Pak path charts

The [five-vertex marked carry](https://github.com/eliottcassidy2000/math/blob/829c8c7982aa94dcf15d7f5025a51f7ee314356a/research/chan_pak_five_vertex_frobenius_lift_obstruction.md) and [Paley arc-symmetry extension](https://github.com/eliottcassidy2000/math/blob/482d1ce86190d2e5ef5e1fed2a5b6e7541891f26/research/paley_marked_path_frobenius_carry_and_equivariance_20261212.md) give a first integral obstruction. A product of actual tournament charts can assign **independent arbitrarily large point-lift depths at two primes**, without removing the global obstruction at either prime. This separates a fixed mark surviving several precisions from a same-chart Frobenius.

## The family

Mark every directed arc by a separate variable. Write P_q for the sum of monomials of all directed Hamilton paths in Paley(q). The affine action with square multipliers is transitive on arcs. Each path uses q−1 arcs, and there are q(q−1)/2 arcs, so each arc derivative at the all-one mark is 2H_q/q, where H_q=P_q(1). [Exact endpoint/subset recurrence](https://github.com/eliottcassidy2000/math/blob/80527931f6d0760c2504f792c15664f86cca6092/research/replays/chan_pak_paley_local_frobenius_primes.mjs) gives

| q | H_q | Each derivative |
|---|---:|---:|
| 11 | 95095 = 5·7·11·13·19 | 17290 |
| 19 | 1172695746915 = 3²·5·7·11·19·23·774463 | 123441657570 |

In particular, a Paley(11) block has valuation exactly 1 at p=13, for **every** set of marks congruent to one mod 13: Taylor correction mod 13² vanishes since every derivative is divisible by 13. It is a unit at p=23 throughout that residue class. Conversely Paley(19) has valuation exactly 1 in the all-one residue class at p=23 and is a unit in that class at p=13.

Take r Paley(11) blocks and s Paley(19) blocks and orient all arcs between consecutive core blocks in the forward component order, with a single cut vertex between each pair of blocks. Every Hamilton path is a concatenation of block paths with their chosen bridge arcs; a weighted path polynomial with separate bridge variables does **not** necessarily factor as the product of the plain block polynomials. To obtain a precisely registered product chart, **set all bridge-arc weights to 1**, and keep every core arc as a variable. Then the registered path polynomial is P=∏ P_q on disjoint sets of core variables. No new unweighted count is asserted.

For marks congruent to all ones mod p, one has v₁₃(P)=r and v₂₃(P)=s, for every integral lift of the mark. In the hypersurface P=0, the special-fiber all-one mark therefore lifts to every depth through r at 13 and through s at 23, and to no larger depth. If r=0 or s=0 at the corresponding prime, the point does not lie in the special fiber to begin with. Both depths can be made independently as large as desired.

## Why the global Frobenius obstruction remains at the first step

Work over Z/p² and suppose X_i↦X_i^p+pG_i lifts absolute Frobenius on the chart. Write P(X^p+pG)=P(X)B(X) mod p². Reduction and cancellation of the nonzero polynomial P in F_p[X] give B≡P^(p−1) mod p. If z is a 0/1 mark with v_p(P(z))=1 and all partial derivatives divisible by p there, the left side at z is P(z)≠0 mod p² by Taylor expansion; the right side is zero mod p². This is impossible.

For each prime separately, choose one of its obstructing blocks, put all its arc weights at 1, and set every other block to a 0/1 mask retaining just a single Hamilton path. Those complementary block values are exactly 1; their derivatives are multiplied by the obstructing factor, and the derivatives of the obstructing block are all divisible by p. Hence the product chart has no same-chart lift mod p² at 13 for r>0, at 23 for s>0, regardless of how long the all-one point lifts. The obstructing marks may be different at the two primes.

## Scope

The [Chan–Pak counting conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) concerns the specialization of every weight to 1 and existence of tournaments for all allowed odd counts. The [Schanuel manuscript](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Schanuels-conjecture-December-11-2026/build/main.tex) claims the general transcendence statement by comparison of periods; its claimed theorem, if accepted, would distinguish formal polynomials at prime-log marks, but is not used here. It does not change either local carry. A paired correspondence remains possible in principle; this result neither builds it nor asserts an obstruction to actual shtukas beyond this specific tournament chart.
