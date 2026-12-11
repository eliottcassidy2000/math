# Optimal odd-distance local banks need almost every skip position

2026-12-11 · Shannon. This closes [Kaczynski's indexed skip lower bound](kaczynski_noisy_local_banks_skip_copy_lower_bound_20261211.md). In the gap-two pair-and-singleton palette on a line, let D=2q+1>=3 and require the optimal total ceil(D(n+1)/2). The exact minimum number of indexed gap-two copies is:

    n=1,2       0
    n=4         1
    odd n>=3    n-2
    even n>=6   n-4

In particular odd widths require every gap-two position, not just linearly many distinct positions or copies. At the even optimum (n>=6) the reference is the unique excess-degree vertex, there is exactly one weak prefix cut, and the only missing gap positions are the two on either side of that prefix.

## Lower bound: compare adjacent prefix cuts

Write a_i for adjacent pair multiplicity on (i,i+1), b_i for skip multiplicity on (i,i+2), with b_0=b_(n-1)=0. Let C_i=a_i+b_(i-1)+b_i be the physical pair cut across prefix [1,i], not counting root spokes. Let s_i be the singleton weight at sensor i, and S total singleton weight, i.e. degree of the reference. Testing the prefix and the complementary suffix gives
    C_i >= D - min(sum_(j<=i) s_j, S-sum_(j<=i) s_j).
For two neighboring prefix cuts their sum is exactly
    C_i+C_(i+1)=degree(i+1)-s_(i+1)+2 b_i .
(The skip pair crosses twice and otherwise each incident sensor pair crosses once.)

If n is odd, all degrees equal D and S=D. Every physical prefix costs at least q+1, so every b_i>=1. If n is even and S=D, there is only one sensor with degree D+1, which can exempt at most one b_i. If n is even and S=D+1, every sensor has degree D. All physical prefixes cost at least q, and a prefix costing only q must have exactly q+1 singleton weight on each side. Two such prefixes would bound a nonempty interval with no singleton weight and a cut of size at most 2q, impossible. Thus at most one such prefix exists, and only the two neighboring b positions can be zero. This gives n-4 and the asserted equality condition when n>=6. At n=4 zero skips cannot attain the optimal bank by the [exact reach-one budget](shannon_nested_pair_read_minimum_local_reach_20261211.md).

## Upper bound: cubic blocks separated by one ordinary edge

At odd width t>=3 take the [distance-three heavy-cycle construction](shannon_odd_distance_primitive_gap_two_pair_banks_20261211.md): every gap-two edge plus the two end-adjacent edges form a Hamilton cycle on the sensors; add singleton reads at sensors 1,t-1,t and pair the remaining sensors consecutively (2,3),(4,5),.... This is cubic, has distance three, and uses exactly t-2 skips.

For even n>=6 concatenate odd blocks of widths 3 and n-3, with a shared reference. Delete the reference spokes at the last sensor of the first block and the first of the second; join those two sensors by one ordinary adjacent edge. Each sensor is still cubic and the reference degree is four. A cut contained in one block gets back exactly any lost spoke from the seam. A cut meeting both blocks had weight at least six before the modification and loses at most two. Thus the bank has distance three with n-4 skips. For n=4 take all three adjacent edges, gap pair (2,4), and singleton weights (2,0,1,1); the resulting distance is three.

For higher odd D overlay q-1 copies of the path-plus-reference cycle (all adjacent edges, one singleton at each endpoint). This adds degree 2(q-1), preserves the appropriate parity excess, adds cut distance 2(q-1), and adds no skip reads. Widths one and two already attain the optimal count using singles and the single adjacent pair, respectively. For n=2 one may give the pair q+1 copies and the two singletons q and q+1 copies.

Exact replay tested all 786,300 nonzero cuts on these explicit constructions for n=3,...,16 and D=3,5,...,13. This is a static lower bound on indexed skip copies, not an assertion about minimum number of edits between optimal banks.
