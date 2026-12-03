# Pollock geometry: the seven-slot rigidity, nonlinear repairs, and a longer certified range

Use F(x)=(x³−x)/6 for tetrahedra (F(x) is the (x−1)st tetrahedral number), T(j)=F(j+1), and O(x)=(2x³+x)/3 for octahedra. Zero summands in certificates can be dropped. This extends the [five-slot Clebsch/Petersen chart](../pollock_five_clebsch_and_defect_20261126/README.md), the [three midpoint matchings of a tetrahedron](../tetrahedral_pair_refinement_20261004.md) and the [nine-octahedral and finite greedy certificates](../pollock_octahedral_nine_dyadic_20261201/README.md). Neither conjecture is proved. [Brady's seven-term result](https://arxiv.org/abs/1509.04316) covers N>exp(10^7), far above the certified lower range here.

## 1. A graph theorem for maximal linear cancellation in seven slots

**Theorem.** Let seven rational linear forms on a three-dimensional rational parameter space span its dual and satisfy ∑l_i=∑l_i³=0 identically. Then, up to a permutation, the forms are (u,−u,v,−v,w,−w,0) for three independent forms. Thus there are **105** labelled rational three-planes: the maximum matchings of K7, with one isolated index. Over the reals there are also exactly **252** planes formed from a golden Clebsch pentagon on five coordinates and a transverse opposite pair on the other two; the real total is 357. The count of twelve real nonrational lines on the five-coordinate Clebsch surface is classical; see [Polo-Blanco and Top](https://www.math.rug.nl/~top/potop.pdf#page=6).

**Proof.** For an identity ∑l_i³=0, differentiate or polarize along a generic vector z to get ∑l_i(z) l_i l_iᵀ=0. Writing this as equality of two positive semidefinite Gram sums shows the positive and negative sign sets each span the full rank r. Thus there are at least 2r nonzero forms. In the equality case, sign counts are always r and r. Crossing the hyperplane of any proportional group, avoiding the others, forces that group to have equal numbers of the two signs. There must be at least r directions to span rank r. So exactly 2r forms means independent opposite pairs (their cubic coefficients have to cancel separately). In particular the six-slot rank-three case and the four-slot rank-two case are rigid.

Now take rank three in seven slots. A zero coordinate gives the six-slot case. If a proportional group of at least two nonzero forms has nonzero aggregate cube, replace it by a single real cube-root form in the same direction. That gives at most six forms of rank three with zero cubic; fewer than six is impossible, while with exactly six the equality case would pair the reduced direction despite its occurring only once. Therefore any repeated group cancels its cube separately, and all remaining active directions are distinct.

Suppose there are j repeated, cube-zero groups and the active forms have rank r. Their counts give 2(j+r)≤7, while span of the original forms forces j+r≥3. The inactive directions are therefore independent modulo the active span, so the linear sum condition holds separately in each. In particular no group of three nonzero multiples can cancel both sum and cube: a+b+c=0 makes the cube sum 3abc. The only nonzero, proportional-group case left is one opposite pair plus five active directions of rank two. These satisfy the Clebsch equations. The rational Clebsch lines all have two pairs and a zero, so they do not supply a new rank-three chart with seven nonzero forms. The twelve other lines have five real distinct directions, giving exactly 12·binom(7,2)=252 real planes, each with a uniquely identifiable proportional pair.

Finally, seven distinct projective directions spanning rank three cannot have a cubic relation with all coefficients nonzero. Choose one target direction. If no five directions are collinear, each radial line through the target contains at most three of the six other points. If some line contains five or six, choose the target off that line (rank three makes this possible), so no radial class exceeds two. Pair the six others across their radial classes; such a perfect matching exists because the largest class has size at most three (order classes consecutively and match opposite positions). The three lines through the chosen pairs avoid the target, so their product is a cubic vanishing on all six and not on the target. Evaluating it against the polarized cube identity is a contradiction. This is the exact role of the graph: in the dual projective plane a perfect matching builds a separating equation.

The theorem forbids a hidden third kind of *rational linear* three-parameter chart for seven cubic summands with fixed total index sum. In an affine chart the three pairs may have different centers, possibly half-integral after re-centering. Nonlinear offset families and architectures that move the total index sum are not excluded.

## 2. A nonlinear repair of the seven-octahedral sphere model

A common-center six-site pairing plus a central site gives 7O(c)+4cR with R a sum of three squares. It categorically misses R=4^j(8b+7). The old five-site nonlinear Clebsch vector y=(9,5,1,−8,−7) has sum and cube sum zero and half squared norm 110. Append two reflected coordinates to get the **literal seven-term identity**
\[
 \sum_{i=1}^5 O(c+b y_i)+O(c+a)+O(c-a)
   = 7O(c)+4c(a^2+110b^2).
\]
The indices are positive once c>max(9|b|,|a|). For odd a,b the normalized residual is 7 mod 8. For example c=10,a=b=1 gives 9130 with indices (19,15,11,2,3,11,9); the normalized residual 111 cannot be reproduced by the common-center three-pair scheme. This is not a claim that 9130 requires seven terms, or that some other center fails.

This repairs the **entire excluded 2-adic class** at the level of solvability of the normalized forms. If R=4^j r with r≡7 mod 8, set b=2^j, a=2^j u. For each requested precision, r−110≡1 mod 8 thus has an odd square root modulo that power of two. The paired chart covers the other 2-adic classes by the three-square criterion. But exact integer targeting is not a consequence: for a finite bank of positive ray norms Q_1,…,Q_m, take a prime ℓ≡−1 mod 8∏Q_i using Dirichlet. Quadratic reciprocity gives (−Q_i/ℓ)=−1 for every i. All values of each binary form a²+Q_i b² have even valuation at ℓ, so choose R≡7 mod8 with v_ℓ(R)=1 by CRT. It evades all such rays and the paired chart simultaneously. This gives infinitely many misses of **any fixed finite ray bank** in the reduced residual problem, despite the successful 2-adic repair. An exact selector must choose a changing non-paired direction, use unlike centers, or move another state variable.

## 3. The nearest integral direction on a symmetric golden pentagon slice

The first real pentagon eigenplane contains the direction (2,φ−1,φ−1,−φ,−φ), by taking the real part of the five-cycle's first Fourier mode. On its reflection-symmetric rational slice put y=(2q,p−q,p−q,−p,−p) and e=p²−pq−q². Directly
\[
 \sum y_i=0,\qquad \sum y_i^3=-6qe,\qquad
 \tfrac12\sum y_i^2=5q^2+2e.
\]
For integral p≥q>0 the least nonzero normalized cubic error |∑y³|/(6q) is one. Equality occurs **exactly at consecutive Fibonacci pairs** (p,q)=(F_{k+1},F_k), where e=(−1)^k. Indeed e cannot vanish over the rationals; if |e|=1 and q≥2 then p<2q, and the move (p,q)→(q,p−q) reverses e and descends. The positive q=1 terminators give (1,1) and (2,1). This explicitly reaches within O(q) of cubic balance for a packet of diameter O(q), without mistaking an irrational line for an integer family. The five tetrahedral heights on this slice are
\[
 5 F(c)+c(5q^2+2e)-qe.
\]
Appending the transverse reflected pair gives seven octahedral terms with height \(7O(c)+4c(5q^2+2e+a^2)-4qe\). The residual −qe or −4qe buys a real change of phase; it does not yet choose an arbitrary absolute height.

## 4. The directed sum graph certifies a longer interval

Put an arc x→x−d for every legal subtraction of a denomination d≥1. The representation budget is distance to zero; layer k is the union of shifted copies of layer k−1. The bitset program computes exactly this graph reachability (positive terms plus the optional zero), with no floating arithmetic. It finds:

| sequence | seed budget | checked through | exact misses | greatest miss |
|---|---:|---:|---:|---:|
| Tetrahedral | 4 | 1,000,000,000 | 241 | 343,867 |
| Octahedral | 5 | 1,000,000,000 | 180 | 11,579 |

For increasing denominations f with increasing gaps, the graph has two particularly useful outgoing arcs: the largest f(a)≤N, and the one at index a−1. If the first residual r is among the finite previous-layer holes E⊆[0,C], the second is r+f(a)−f(a−1). If the backward gap is >C, it lies above all the holes. For a₀ the first used index above the certified bound L, it therefore suffices to check the backward gap at a₀ is >C, and at the final index A both f(A+1)−f(A)−1≤L and f(A)−f(A−1)+C≤L. Monotonicity then certifies the whole interval through f(A+1)−1 at one extra term, with only old misses subject to the finite small-hole check. This is the earlier two-edge lift applied to a larger independently checked seed, not a different asymptotic estimate.

| lift | first index a₀ | last index A | certified height endpoint |
|---|---:|---:|---:|
| Tetrahedral 4→5 | 1816 | 44713 | **14,900,761,196,859** |
| Octahedral 5→6 | 1144 | 22360 | 7,453,880,162,040 |
| Octahedral 6→7 | 22361 | 1930527 | **4,796,639,237,271,682,143** |

The small-height check fills all 241 tetrahedral holes with a fifth term. In octahedra it leaves exactly twelve six-term misses (maximum 309), all filled by a seventh. So the two bold endpoints are contiguous certificates with the conjectured budgets, not estimates of the first counterexample. The two ranges are not claimed to be a literature record. Beyond them the graph still needs a way to select a good outgoing edge without just increasing a finite cutoff.

## Replay

Compile and run the exact search:
    g++ -O3 -march=native -fopenmp layer.cpp -o layer
    OMP_NUM_THREADS=8 ./layer t 1000000000 4 >tet.txt
    OMP_NUM_THREADS=8 ./layer o 1000000000 5 >oct.txt
    node verify.js tet.txt oct.txt
Zero-padding means at most the requested number. The C++ uses about 250 MB of raw bit storage at a billion; different thread counts change no output. The Node checker independently rebuilds the low graph near the exceptional sets and verifies every lift endpoint exactly with BigInt, and the geometric example and Fibonacci identities.
