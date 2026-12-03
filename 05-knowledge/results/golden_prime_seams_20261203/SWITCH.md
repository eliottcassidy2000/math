# One cut and one five-row residue recover the four Fermat flips

**FINITE-EXACT.** On each of the two prescribed Fermat hosts, one binary cut-rank measurement and the five-row score modulo five recover every intermediate subset of the four physical arc reversals. Alternatively, when the same subset acts on both hosts, its two row residues determine the three exterior switches. The core switch is invisible to both residues and is recovered by one bit of the ordinary Hamiltonian count.

The starting examples at 233 and 1,631 used two directed length-two paths. Their 233 → 235 and 1,631 → 1,633 endpoints had five positive tetrahedral rows. The same degree-transfer pattern cannot give a five-row unit step at either Fermat start. The later construction replaced it with one active core arc and three disjoint adjacent transpositions in a transitive flank. The notation below uses those exact published boards and fixes the archive's arc order as the correspondence between them. [Small switches and the hostile six-site restriction](../prescribed_start_primegame_f1_20261203/README.md) · [Four-flip hosts](../five_site_fermat_lifts_20261203/LIFTS.md) · [Two-path obstruction](../five_site_fermat_lifts_20261203/ROWS.md)

| Host order | Ordinary Hamiltonian counts | Five-row totals | Arc reversals in bit order \((a,b,c,d)\) |
|---:|---|---|---|
| 51 | 65,537 → 65,539 | 32,768 → 32,769 | \(9\to8,\ 21\to20,\ 26\to25,\ 32\to31\) |
| 91 | 458,759 → 458,761 | 229,379 → 229,380 | \(8\to12,\ 69\to68,\ 77\to76,\ 89\to88\) |

At a marked vertex of outdegree \(j-1\) the contribution is \(F(j)=(j^3-j)/6\). One change of index has weight \(F(j+1)-F(j)=j(j+1)/2\). Write \(S_1,S_7\) for the totals of the five fixed marks and \(H_1,H_7\) for the ordinary path counts. Each flank remains transitive after any subset of the three disjoint adjacent transpositions, so only \(a\) changes the ordinary count. The integrality of the pulses gives the complete tables in four equations:

\[
\begin{aligned}
H_1&=65537+2a,&S_1-32768&=55a-231b-351c+528d,\\
H_7&=458759+2a,&S_7-229379&=-3160a-1431b+1891c+2701d.
\end{aligned}
\]

On each host its sixteen integer scores are distinct. Checking the sixteen bits also shows that the only settings where \(H_i=2S_i+1\) are the all-zero and all-one masks. Hence the synchronized five-row endpoints hold on both hosts. The precise sevenfold defect is \(7H_1-H_7=12a\). Applying all four switches together lands twelve below \(7\cdot65539\) on the upper board.

## What survives reduction modulo five

Let \(u=S_1-32768\pmod5\) and \(v=S_7-229379\pmod5\). Then
\[
 (u,v)=b(-1,-1)+c(-1,1)+d(-2,1)\quad\text{in }\mathbb F_5^2.
\]
The image of \((b,c,d)\), in binary lexicographic order, is
\[
 (0,0),(3,1),(4,1),(2,2),(4,4),(2,0),(3,0),(1,1).
\]
Thus the fibers on the synchronized sixteen-state family have size exactly two, distinguished by \(a=(H_1-65537)/2\). For independent histories of the two boards the formula for a common triple of neutral bits requires an additional synchronization assumption.

**One cut on a single board.** For a cut with one side \(U\), set \(E(U)\) equal to the sum of the two directed cut-matrix ranks over \(\mathbb F_2\). The following cuts have the indicated readings at all sixteen states. [Direct binary-rank checker](switch_certificate.py)

| Host | \(U\) | \(E(U)\) |
|---|---|---|
| 51 | \(\{2,3,7,8,13,19,20\}\) | \(11+a+2b\) |
| 91 | \(\{6,7,10,11,12,15,67,68,77,78\}\) | \(16-a+2b+2c\) |

At order 51 the entropy yields \(a,b\). The four possibilities for \(c+2d\) are distinct modulo five and \(u\) determines their value. At order 91 the parity of the entropy gives \(a\), and hence the entropy gives \(b+c\). When \(b+c=0\) or \(2\), the phase \(v\) distinguishes the two possible \(d\)'s. When \(b+c=1\), the residual possibilities \(-b+c+d\) are \(-1,0,1,2\), all distinct modulo five. This proves recovery on both calibrated hosts. The previous two-entropy decoder works on each host without observing a marked score. Two different candidate transits in the 1,631 example give identical six-site adjacency and distinct Hamiltonian responses, which explains the role of the labelled host in either prediction. [Original entropy decoders](../five_site_fermat_lifts_20261203/LIFTS.md) · [Host dependence](../prescribed_start_primegame_f1_20261203/README.md)

**PROVED criterion for a general pair.** Suppose two hosts carry \(k\) corresponding disjoint index exchanges, one marked endpoint per exchange, and the same switch bits. Take the two signed triangular-number jumps of switch \(j\) as a column \(v_j\in\mathbb F_5^2\). The two marked residues distinguish every subset of a specified set of switches, with the others held fixed, exactly when \(\sum_j e_jv_j\ne0\) for every nonzero ternary vector \(e\in\{-1,0,1\}^k\) supported on that set. Indeed, the differences of pairs of distinct bit vectors are exactly the nonzero ternary vectors. An invisible column always costs at least one further binary observation. The construction above realizes the criterion on its three exterior columns and exhibits a physical observable for its invisible column.

This test applies at any pair of starting heights once the ordinary counts, physical arcs, and marked rows are supplied. These hypotheses are substantive. At the prime 999,563 the numerical constraints alone exclude a normalized four-exchange unit step on the lower board with five positive slots, even allowing arbitrary signs and repeated row values. Arbitrary-prime realizability remains **OPEN**. The five colors here are residues of marked graph scores. Identifying them with Frobenius data across different primes would require an arithmetic map. [Paired-prime sieve and boundary conditions](../five_site_fermat_lifts_20261203/ROWS.md)

A concurrent construction uses two core flips and three flank flips on a different order-51 board, and four flips on an order-102 board. Its upper-board entropy pair gives one bit and a population count, so interior switches can share readings. It independently rules out preserving both the first and second moments of the five positive marked indices at either Fermat step. [Alternate hosts and moment obstruction](../fermat_prime_septuple_pollock_switch_20261203/README.md)

Run `python3 switch_certificate.py` in this directory to evaluate all 32 labelled boards. The inherited verifier `python3 ../five_site_fermat_lifts_20261203/lift_check.py` independently counts the 16-site cores by subset dynamic programming and checks the original entropy decoders.
