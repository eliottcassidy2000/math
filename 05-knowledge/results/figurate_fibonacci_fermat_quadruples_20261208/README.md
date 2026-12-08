# 3, 5, 15, 51 versus 1, 3, 21, 55: a shared cycle compiler, not a shared predicate

The first four are exactly the nondegenerate odd constructible lengths attained by triangular or pentagonal layers, from the [polygonal cutoff](../constructible_polygonal_tournament_lifts_20261208/README.md). The second are the positive triangular Fibonacci numbers, by [Luo Ming](https://www.fq.math.ca/Scanned/27-2/ming.pdf). A common cycle polynomial explains why these worldviews keep meeting; a new seven-vertex switch shows the cost of going from one quadruple to the other in a physical tournament.

## 1. The same empty and two-position schedules

Write I_m(z) for the independent-set polynomial of a cycle of m positions. Its constant term plus its quadratic coefficient is
\[
1+[z^2]I_m(z)=1+m(m-3)/2=T_{m-2}.
\]
There is a direct marked bijection here. Fix the Hamiltonian spine on positions 0,...,m−1. Its free chords are unordered nonconsecutive pairs in the linear order. Each chord except (0,m−1) is literally a nonadjacent pair in the cyclic order; send the exceptional wrap chord to the empty schedule. This retains all other labels, not just cardinality.

The [Moore branch-ring archive](../moore57_fibonacci_triangular_branch_cycles_20261128/README.md) reads these as a no-detour or two-separated-detour schedule. It gives 1,3,21,55 at m=3,4,8,12. Its actual physical counts depend on sheet monodromy, so this projection is not a Moore existence or cycle-count result. The [domino tournament archive](../seven_path_fifteen_choices_20261130/TRIANGULAR.md) instead reads F_m as the number of distinct tournament classes in a marked monomer–domino family. These coincide with the free-chord counts at exactly m=4,8; for 55 the Fibonacci family occurs at m=10 and the free-chord count at m=12. Here 21 counts states, not the number of paths in one state.

The exact shared polynomial with the golden geometry is
\[
D_m(x)=x^m I_m(-x^{-2}).
\]
A matching of a cycle is the same as an independent set in its cycle of edge addresses. This is the [signed-cycle determinant construction](../odd_polygon_golden_trace_compiler_20261208/README.md). Taking two unweighted schedule coefficients gives the triangular side; giving **all** schedules the signed weights and imposing a primitive trace return gives the geometric side. At 5 the primitive return is the golden quadratic. The two lists are different projections of this common set of configurations, not images under one permutation of their integers.

## 2. At seven vertices, 55 and 51 can share 21 closing cuts

The [archived H=55 board](../seven_path_fifteen_choices_20261130/FIBERS.md) has three Hamilton cycles up to rotation, hence 21 closing paths and 34 open paths. Its quadruple (1,3,21,55) reads automorphism order, directed cycle count, closing path count, and total ordered path count. The total is F_10=F_8+F_9=21+34, but 21 is a sector and not a valid total tournament path count.

The [cyclic Fermat reader](../chanpak_pentagon_run_factorial_20261208/README.md) puts B=C3⇒TT_m in one block of a directed triangle and uses a singleton at each of the other two corners. It gives H=3+12·2^m. Here a directed Hamilton cycle must traverse the B block once: each re-entry would require another copy of both outside singletons. Thus the cycle count is H(B)=3 for every m, and the number of closing paths is 3(m+5). For m=0 this gives H=15 with 15 closing paths; for m=2 it gives **H=51 on seven vertices, with 21 closing and 30 open**. The order-7 Fibonacci board and the order-7 Fermat witness conserve the *size* of the closing sector while changing the open sector by four. But there is not automatically a bijection preserving its individual cycles.

**New marked switch.** Start at that specific archived H=55 labelled board (its three cycles anchored at zero are 0216543, 0241653, 0243165). Reverse comparisons on {1,2} and {2,3}. At the two intermediate states and the final state, direct path enumeration gives:

| named comparisons flipped | total | closed | open |
|---|---:|---:|---:|
| neither | 55 | 21 | 34 |
| {1,2} only | 41 | 14 | 27 |
| {2,3} only | 59 | 28 | 31 |
| both | 51 | 21 | 30 |

The two orders have the same endpoint but different intermediate readings. The first removes one cycle, the other adds one; at the end the old 0216543 is replaced by 0231654, and the other two cycles are unchanged. **Exactly one closing cycle must turn over to reach H=51 from this marked board at order seven.** There are nine comparisons not used by any of the three old cycles. Every way to keep all three old cycles is one of the 2^9 assignments on those comparisons, and none has H=51. No one-comparison change of any kind reaches 51 either, so the displayed two-flip path and one-cycle turnover are both sharp. The two-flip endpoint is not the canonical Fermat witness from the preceding paragraph: that particular witness class is three reversed arcs away, minimizing over all 7! relabelings. Both realizations have the same H and the same number of closing paths. This is a physically meaningful marked-versus-scalar distinction, not a claim about arbitrary larger orders.

## 3. A third quadruple via the same triangular gate

The positive triangular Mersenne numbers are exactly **1,3,15,4095**. Set N=2^k−1 in the triangular test x²=8N+1. Then x²+7=2^(k+3); the [Ramanujan–Nagell theorem](https://projecteuclid.org/journals/arkiv-for-matematik/volume-4/issue-5/The-diophantine-equation-2nx27/10.1007/BF02591625.pdf) gives k=1,2,4,12 for positive N. Thus it shares 1,3 with the Fibonacci list and 3,15 with the constructible list, but 4095 has a repeated 3 and fails the constructible odd-length test.

By contrast the **constructible tournament ray** N=3(1+2^k), k>=2, has only one triangular landing: 15. Indeed x²=8N+1 gives ((x−5)/2)((x+5)/2)=3·2^(k+1). The factors differ by 5 and are coprime, because their product is prime to 5. The odd factor is 1 or 3 and must be the smaller. The only options are (1,6), giving k=0 outside the ray, and (3,8), giving k=2. Therefore 51 is a pentagonal landing, not a delayed triangular one. Likewise N=2^k+1 itself is triangular only at N=3 for k>=1: x²−9=2^(k+3) makes x−3,x+3 powers of two differing by six, necessarily 2 and 8. The same square gate explains precisely when changing the sign or multiplier changes the finite intersections.

## 4. Other exact echoes across earlier sessions

* **Golden clocks and norm fields.** Fibonacci doubling gives 21=F4·L4=3·7 and 55=F5·L5=5·11. These Lucas factors 7 and 11 are exactly the non-Fermat constituents of the two lengths. The corresponding real trace fields have degrees 6 and 20, with genuine odd factors 3 and 5. The 15- and 51-length trace degrees are 4 and 16. The [phase gluing formula](../odd_polygon_golden_trace_compiler_20261208/README.md) explains these products and the extra inversion bit. It does not prove Luo's theorem.
* **Euclid's two factors.** The prime packets (3,5), (3,7), (5,11), (3,17) feed the same odd-leg formula and give (15,8,17), (21,20,29), (55,48,73), (51,140,149). This puts the two lists on adjacent branches of the same primitive-right-triangle construction, while preserving odd leg rather than cycle length. Compare the archive's [Fermat-15 and Moore bridge](../micro_macro_descent_atlas_20261205/BOW-TIE-PETERSEN-FERMAT-AND-NINE-CUBE-BASINS.md).
* **A second Gaussian-level square.** The [5,11,15,33 chart](../five_eleven_fifteen_thirtythree_synthesis_20261208/README.md) changes base factors before transferring: 5 and 11 both belong to the level-3 Mathieu selection, but their threefold levels do not supply group elements of those orders. Here 5 and 11 are also precisely the factors of F10=55. This is another reason to keep group element order, modular level, and Fibonacci product separate.
* **Moore's 56-sheet return.** On the [rooted branch chart](../moore57_fibonacci_triangular_branch_cycles_20261128/README.md), 55 can count schedules but cannot count fixed sheets: a permutation cannot move exactly one point. Every value in {3,5,15,51}, and 1,3,21 from the other list, is in contrast a possible fixed count for an abstract even permutation of 56 labels, by putting the remaining odd number of labels in one cycle. No claim that these permutations occur as Moore holonomy is needed.
* **The 1,3,5,9 four-card ladder.** These are the old individual tournament costs 1 and 1+2^k for k=1,2,3 (a transitive spine with one long comparison reversed). The first three meet the present lists, while 9 is a realized Hamilton path count but is not a constructible odd side count. The [39-point chess flag](../simplex_tournament_mod18_20261205/CHESS39-TETRAHEDRAL-TRANSITION.md) uses those weights as multiplicities on a different address space.

The profitable unification is **retain the address of the parts**. A signed cycle polynomial, a square test, and a marked tournament can agree on a number without permitting the same continuation. The two-flip square gives this principle a literal form at the endpoint pair 55 and 51. It does not imply Chan–Pak.

Replay: node verify.cjs.
