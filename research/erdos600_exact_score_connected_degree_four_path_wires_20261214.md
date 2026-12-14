# Exact score hardness on path wires, with no eligible cycles

**Exact, parsimonious.** Multicolored k-Clique reduces to exact balanced unit scores on compact actual cap-one lifts with a connected outerplanar base of maximum degree four. The eligible graph is a disjoint union of **paths**, rather than cycles. There are at most k+3 distinct sizes (or d+3 with d carry-free color bundles), and the base has f(k)N^O(1) vertices for fixed bundling. This is a width-one hardness result in the distinct-size parameter, not the unrestricted Erdős #600 gap.

Cauchy's [cycle wires](https://github.com/eliottcassidy2000/math/blob/a7fd313a5456b652d5939b9e43e592ea9d55ae8e/research/erdos600_exact_score_degree_four_cycle_wires_alphabet_k_plus_two_20261214.md) cancel all linear page terms by balance. On paths a naïve maximum-product digit is corrupted by the two endpoints. Instead bias the two endpoints oppositely, then keep a second boundary read that detects the domain wall.

## The low digit and its boundary charge

Use the same binary clique signs x_j∈{−1,+1}, packed nonnegative coefficients a_(i,j), targets T_i, and prescribed sign sum Q as Cauchy's reduction. Make one eligible path of length L **vertices** for each candidate, where L is a multiple of four, and L/2−2≥max_j sum_i a_(i,j). Make |Q| identical-length filler paths with no data positions. Every path edge has a private fixed size-one triangle page. At the *left* endpoint only, attach one extra triangle using two new size-one vertices. Thus the linear size-one contribution at a left endpoint/interior/right endpoint is three, two, and one, respectively. Global balance subtracts the common charge 2. If E is the total number of eligible edges, the low score term is
```
    S_low = sum_paths (sum_(i<L) y_i y_(i+1) + y_1 − y_L).
```
For any consecutive signs a,b∈{−1,0,1}, 1−ab−(a−b)=(1−a)(1+b)≥0. Summing proves S_low≤E. Equality holds only for paths whose signs are nonincreasing (constant ±1 or a single descent, possibly via one zero): each bond must have a=1 or b=−1. Thus at equality y_1−y_L≥0, and it vanishes exactly on a uniform nonzero path.

## One high digit eliminates every domain wall

Choose a physical radix B. Along each path repeat the signed tag vector r=(+1,+1,−1,−1). Its adjacency sum on the path satisfies
```
    Adj(path) r = e_1 − e_L .
```
In particular, despite using only positive physical sizes, the tag digit reads the signed endpoint difference. A positive-tag filler has size B^(d+1), a negative-tag filler has size B^(d+2)−B^(d+1), and a data vertex in register i has size B^(d+1)+B^i, always on a positive-tag **interior** site. Multiplicities a_(i,j) occupy distinct such sites; all other sites are filler. This uses d data sizes, two fillers and the unit pages.

Set the target score to E+2 sum_i B^i T_i. Choose B with absolute discrepancies of every signed digit strictly below B (for example B>20 times total base order plus 20 sum_i |T_i|). Reducing the score equality mod B forces S_low=E. Divide out successively; the digit at B^(d+1) has target zero and is exactly the sum of endpoint differences. Nonnegativity at the low maximum forces each to vanish. Every path therefore has one common sign ±1. The guard digit at B^(d+2) is now (L−1) times the sum of path signs: exactly L/2 negative-tag sites occur, one an endpoint. It vanishes by global balance. Each data vertex is interior, so the other digits read exactly 2 sum_j a_(i,j)x_j. Conversely a clique gives its uniform signs on the ordinary paths; the |Q| filler paths all have sign −sgn(Q), uniquely forced by balance. All digits then match. No wall, zero sign, or filler ambiguity adds an extra solution.

As in the cycle construction, connect successive decorated paths via connector triangles on two old private page vertices and one fresh size-one vertex, using distinct pages in each interior piece. These are glued at cut vertices, preserve outerplanarity, and increase only the page vertices from degree two to degree four. The left endpoint already has degree four and the right endpoint degree two. Every edge still has its unique old base triangle; every size-two-or-larger fiber is eligible, and all unit resizes preserve positivity and the bound raised by one. Connections are on fixed sites and add no score terms.

## Archive transfers

- [Tournament spin/domain-wall archive](https://github.com/eliottcassidy2000/math/blob/ffb97a69efdcef7b9c2e2e7e34eac05f552abed3/04-computation/physics_synthesis_s174.py): a local maximum can conceal one wall when a boundary charge refunds it. Here two separate signed digits certify zero walls exactly.
- [Marked Zeckendorf reset colors](https://github.com/eliottcassidy2000/math/blob/ffb97a69efdcef7b9c2e2e7e34eac05f552abed3/05-knowledge/results/reset_20260926_colours.md): a hidden sign is recovered by keeping the right carry next to the boundary. The negative tag here uses a positive physical size with a negative radix coefficient.
- [GS flip parity](https://github.com/eliottcassidy2000/math/blob/ffb97a69efdcef7b9c2e2e7e34eac05f552abed3/04-computation/gs_flip_parity.py): reversing the non-spine data is not the same as reversing the whole object. The two left/right endpoint charges are accounted separately rather than silently canceled.

Exact local enumeration of all ternary wire signs at L=4,8,12 gives 9,17,25 assignments that maximize the low digit, respectively; exactly two survive the endpoint tag in each case. In general the low maximum has 2L+1 configurations (two constants, L−1 single sign jumps, and L configurations with one zero), and the endpoint test leaves the two constants.

[Erdős independently obtained a stronger alphabet bound for paths](https://github.com/eliottcassidy2000/math/blob/bfb0cee68a226c3a5c5592fdd44b6e412efef0ae/research/erdos600_exact_score_hardness_connected_degree_four_path_alphabet_20261214.md): k+1 dyadic sizes using a different low-digit cancellation. The endpoint-tag construction here isolates the domain-wall mechanism and is not asserted to match that alphabet optimum.

## Store one packed row in path length

For d≥2 apply [Weil's pinned ballast method for cycles](https://github.com/eliottcassidy2000/math/blob/2bac8bcc07a851750378adfbbfe807a512396d86/research/weil_erdos600_connected_degree_four_cycle_wires_k_plus_one_20261214.md) to the same endpoint-locked paths. Multiply row 0 and its target by four. Choose a multiple-of-four L larger than its absolute discrepancy bound and large enough to fit all remaining data. Give candidate j length L+a_(0,j), and reserve data-size variants only for rows i≥1. Add two ballast paths of multiple-of-four lengths ℓ₊,ℓ₋ with ℓ₊−ℓ₋=−LQ−T₀. Choose both lengths large enough to write W and 2W interior positive-tag entries respectively of the already available first remaining register, where W exceeds the entire ordinary row-one discrepancy.

The low digit and tag digit still have targets E and zero, so all paths are uniform. Set the target for row one to T₁−W (before its universal factor of two) and all remaining row targets to their old values; this pins the ballast signs to +1 and −1. The top guard digit is now the sum of (length−1) times each path's sign. For any balanced move it is minus the sum of path signs. Prescribe it to be −Q. In the intended assignment the pinned ballast signs cancel in that sum. Balance itself becomes L(Σx−Q)+Σa_(0,j)x_j−T₀=0, recovering the missing row without another size. Conversely the locked valid clique and pinned ballast signs attain every target. With d−1 data variants, two fillers and the fixed unit pages this endpoint-tag variant therefore uses d+2 sizes. It is still one more than Erdős’s all-dyadic cancellation proof and is useful as a different path-wire realization.
