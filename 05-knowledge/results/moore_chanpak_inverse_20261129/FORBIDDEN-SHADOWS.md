# How much does it cost to complete the cycle descriptions of 7 and 21?

**PROVED with a finite exact step.** For an abstract graph \(G\), let \(m(G)\) be the least Hamiltonian-path count of any tournament in which the intersection graph of a selected list of directed odd cycles is exactly \(G\). The earlier classification gives one abstract conflict graph of independence-polynomial value seven and six of value twenty-one. The same scalar value twenty-one gives four different minima after the other cycles of the tournament are included. [THM-5312, graph forms of 7 and 21](../../../01-canon/theorems/THM-5312-gluing-targets-below-125-one-shared-vertex-forces-p-plus-q-plus-7-corrected-overlap-bound-and-the-conflict-graphs-of-7-and-21.md) · [Exact checker and witnesses](shadow_minima.py)

| Marked conflict graph \(G\) | \(I(G,2)\) | Least actual count \(m(G)\) | Least order at the minimum |
|---|---:|---:|---:|
| \(K_3\) | 7 | 9 | 5 |
| \(K_{10}\) | 21 | 23 | 6 |
| \(K_8\) with one edge removed | 21 | 23 | 6 |
| \(K_3\) and an isolated vertex | 21 | 27 | 8 |
| \(K_6\) with two adjacent edges removed | 21 | 29 | 7 |
| \(K_6\) with two disjoint edges removed | 21 | 29 | 6 |
| \(P_4\) | 21 | 31 | 7 |

For each connected graph in the table, all the selected cycles lie in one strong component of the tournament. The strong component can be taken as the entire host, because Hamiltonian-path counts multiply over the ordered strong components. Busch's strong-tournament minimum is 45 at order eight and is nondecreasing. The witnesses in the table all have count below 45. Thus enumeration through order seven settles every order for these six connected cases. [Busch's strong-tournament minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3)

For the disconnected case take the union of the support of the three intersecting cycles and, separately, the support of the cycle disjoint from all three. These two disjoint induced subtournaments have path counts at least nine and three. By combining all odd-cycle packs confined to the first with all those confined to the second, the full tournament has at least \(9\cdot3=27\) paths. The ordered join of the smallest nine-count witness from the first row and a directed triangle gives equality at order eight. Smaller order is impossible since these supports require at least five and three sites respectively. [THM-4940, positive packing expansion](../../../01-canon/theorems/THM-4940-odd-cycle-packing-counts-in-every-base.md)

**Finite universe and replay.** Run `python3 -B shadow_minima.py` in this directory with nauty's `gentourng` on the path. For every tournament isomorphism type of order three through seven, the program lists each simple odd directed cycle once, distinguishing cycles that share a support. No three cycles can be pairwise disjoint on these orders. Hence the total is exactly one plus twice the cycle count plus four times the number of disjoint pairs. For a host of count at most 45, test subsets of the listed cycles. Within each subset, its disjointness graph is recognized by its degree sequence. Each sequence used identifies a unique graph: the nonisolated part is empty, a single edge, two adjacent or disjoint edges, a three-leaf star, or a four-vertex path. The program prints one certificate at each best count and order, with tournament upper-triangle word and indices of the cycles. The disconnected case is constructed by the ordered join above.

For \(P_4\) the seven-site minimum also follows at the level of marked support from the [triangle-free host formula](CYCLES.md). The path therefore occurs at its smallest possible site count yet forces ten extra Hamiltonian paths beyond its abstract value. This provides a finite benchmark for any interpretation identifying a Moore construction with a forbidden tournament count. A graph can encode exactly the selected incompatibilities of a forbidden integer, while every physical completion increases its count.

## The first diameter-two Moore graph under the same map

**PROVED with a finite exact step.** For the pentagon the same minimum is **149**. Its independence polynomial is \(1+5x+5x^2\), giving \(I(C_5,2)=31\). Thus the least completion of the four-vertex path has the same scalar value as the abstract pentagon. Completing the pentagon requires 118 further units. A witness has nauty upper-triangle word `1010111111011111111101111101` on labels 0 through 7. For verification, five directed triangle supports have bit masks 7, 88, 38, 25, 224 in cyclic order of their disjointness graph. The complement of a pentagon is again a pentagon.

The exact host-order formula excludes orders below eight. Any connected marked pentagon lies within one strong component, and every strong tournament from order eleven on has at least 225 paths. At orders eight and nine enumerate all 6,008 and 178,133 strong isomorphism classes respectively. Exactly 200 order-nine classes have at most 149 paths. Take every one of their 512 one-site extensions, producing 102,400 labeled inputs at order ten. Every strong ten-site candidate of height at most 149 occurs up to isomorphism among these, since it has a strong one-site deletion and deletion cannot increase the path count. The latter fact also follows directly by the positive packing expansion. On each input the subset/endpoint recurrence counts paths exactly. For heights at most 149 the checker lists directed odd cycles and tests for a chordless five-cycle in their disjointness graph. The best eight-site count is 149, and neither later order improves it. [Reproduction code](pentagon_minimum.cpp) · [Moon's strong deletion theorem](https://doi.org/10.4153/CMB-1966-038-7)

From this directory run

```sh
c++ -O3 -std=c++17 pentagon_minimum.cpp -o /tmp/moore-pentagon-minimum
{ gentourng -qc 8; gentourng -qc 9; } | /tmp/moore-pentagon-minimum
```

For the full degree-two Moore family the abstract values have a simple formula. The two transfer eigenvalues for the independent sets of a cycle at activity 2 are 2 and −1 (equivalently take the trace of the \(n\)th power of the matrix with rows \((1,2),(1,0)\)). Thus
\[
 I(C_{2r+1},2)=2^{2r+1}-1,\qquad
 m(C_{2r+1})\ \ge\ 9\cdot5^{r-1}\qquad(r\ge1).
\]
The path-count inequality uses the strong component of order at least \(3r+2\) and Busch's exact floor there. The smallest member thus produces the actual abstract hole 7. The subsequent abstract values are 31, 127, 511, and so on. The ratio of physical to abstract count is at least \((9/10)(5/4)^r\), so the discrepancy grows exponentially even in the degree-two family. This does not decide realizability of the abstract value in tournaments with other marked graphs.

## What the two other known Moore graphs actually predict in this model

**FINITE-EXACT.** The Petersen and Hoffman–Singleton graphs evaluated as marked conflict graphs give **461** and **6,733,181,901**, respectively. Both values are attained by explicit tournaments. For Petersen, identify vertices with the pairs from five symbols and independent sets with intersecting families. The coefficients are \(1,10,30,30,5\). The eight-site tournament with nauty upper-triangle word `1111010111100111111101111111` has exactly 461 paths. [Independent endpoint count](marked_readout.py)

For Hoffman–Singleton use its affine model with five pentagons on one side and five pentagrams on the other. There are \(11^5\) independent selections on the first side. Delete their neighbors on the second side. The five remaining pentagram contributions then multiply. Summing these with the first-side weights gives 6,733,181,901. A literal **35-site tournament** attains the same integer. Use the one-arc join with addresses \(u=6,v=863199467\). More explicitly, take the left block \(C(u)\) and the right block \(C(v)^{\mathrm{op}}\), orienting every interblock arc right to left except the left-root to right-root arc. In \(C(a)\) the spine has sites \(i=0,\ldots,\operatorname{bitlength}(a)-1\) oriented in increasing order, and site \(i\) beats the root exactly when bit \(i\) is one. The inherited apex recurrence gives \(F(u)=5\), \(F(v)=138157125\). The join formula, since \(v\) is odd, reads
\[
 (u+1)(v+1)+F(u)F(v)=6042396276+690785625=6733181901.
\]
Thus neither of these two Moore figures creates a scalar obstruction under this specific map. No hypothetical degree-57 graph was used to build either witness. [Affine incidence model](../moore57_thirteen_20261125/moore_chart.py) · [One-arc join formula and root conventions](../chanpak_exact_band_and_low_spokes_20261126/README.md) · [Replay](marked_readout.py)

**CONDITIONAL restriction at degree 57.** For any triangle-free, square-free regular graph on \(n\) sites of degree \(d\), let \(e=nd/2\) and \(w=n\binom d2\). Inclusion-exclusion gives
\[
\begin{aligned}
i_2&=\binom n2-e,\qquad i_3=\binom n3-e(n-2)+w,\\
i_4&=\binom n4-e\binom{n-2}2+w(n-3)+\binom e2-w
           -n\binom d3-e(d-1)^2.
\end{aligned}
\]
Here two required edges form a wedge or a matching, and three edges on four sites form a claw or a three-edge path. Four edges on four sites would give a triangle or square. Substituting \((n,d)=(3250,57)\) gives \(i_2=5{,}187{,}000\), \(i_3=5{,}420{,}415{,}000\), \(i_4=4{,}172{,}340{,}672{,}500\). Thus \(I(G,2)\equiv5\pmod{32}\) for every hypothetical degree-57 Moore graph, independently of its isomorphism type. This congruence admits tournament counts, including 5 itself.
