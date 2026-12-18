# The 25-reflection: square-sum births and Selberg's signed polynomial on the same edge register

Extends the repository's [first-reflection bracket result](../05-knowledge/results/procgen_brackets_20260924_pairings_transitions.md), [prime-square decoder](../05-knowledge/results/decoder_prime_square_20260925.md), [3–4–5 component / edge-birth atlas](../05-knowledge/results/monster_levels_square_sum_7_21_20261022.md), [port census](../05-knowledge/results/square_sum_ports_20261023/verify.py), and [odd-square Pythagorean chart](../05-knowledge/results/odd_square_20260921_triangles.md). Analytic input: [Henriksson, §3](https://hexagonmath.org/pdf/2612.03876v1) and our [equation atlas](henriksson-selberg-equation-atlas-squares-aliquot-tournament.md). What follows is an exact finite coefficient/graph dictionary, not a transfer of the zero-construction proof to the square-sum graph.

## 1. The two reflections and the 3–4–5 transition

For an odd root u, the layer x+y=u² pairs each index i=1,…,(u²−1)/2 with its complement. Retaining both ends in the strict next-odd-square bracket ((u−2)²,u²) is equivalent to (u−2)²<i and 2i<u². Indeed, the smaller endpoint must lie above the left wall and the larger one is automatically below u². Thus the repository's nontrivial-multiple test is literally the marked *small endpoint* of a bracket-internal square-sum edge. The lists are i=2,3,4 at u=3 and i=10,11,12 at u=5, by direct inspection. For u≥7, 2((u−2)²+1)>u², so these are all the internal layers, and the prime marks are exactly 2,3,11. Their named edges are (2,7), (3,6), (11,14), with widths 5,3,3. The last mark also satisfies 11=σ(6)−1, so it is the unique prime p coprime to 6 with σ(6p)=σ(6)². This is the 20→41 aliquot mechanism on the actual square edge (11,14), not a new prime criterion.

The archived Q_12 has paths on {2,7,9}, {4,5,11,12}, {1,3,6,8,10}, with sizes (3,4,5). Its size split is a vertex count. The 25-layer instead has exactly twelve edge slots, sampled on the small shore 1,…,12, with their other endpoints 24,…,13. The pivotal arrival ports, in order, are:

| Arrival | 25-layer edge | Width | What the edge does |
|---|---|---|---|
| 13 | 12—13 | 1 | Welds the 4- and 5-vertex components with the help of 3—13 (sum 16). |
| 14 | 11—14 | 3 | Welds the 3- and 4-vertex components with the help of 2—14 (sum 16). |
| 15 | 10—15 | 5 | Also touches 1 through sum 16. Q_15 has its unique spanning path with ends 8 and 9. |
| 16 | 9—16 | 7 | Extends the end 9, and is the squared-leg identity 3²+4²=5². |
| 17 | 8—17 | 9 | Extends the other end 8. |
| 18 | 7—18 | 11 | Reaches an interior port instead. The candidate 18—18 at sum 36 is the missing diagonal, not a second edge. |

At 16,17,18 the sole lower neighbor is the displayed one, from the exact interval [n+1,2n−1] for allowed squares. The first two extend the known unique path. Deleting leaf 18 from any hypothetical spanning path of Q_18 would make 7 an endpoint of a spanning path of Q_17, but the unique path of Q_17 ends at 16 and 17. This recovers the archive's first failure with the port retained.

A different read on the same slots is furnished by the odd-square triangle chart: for layer u², an edge i—(u²−i) with gap v², v odd and coprime to u, recovers the triple (uv,i,u²−i). This follows from (u²−i)²−i²=u²v². At u=5 these are exactly 12—13 (gap 1, triple 5–12–13) and 8—17 (gap 9, triple 15–8–17); those two edges occupy the archive's folded-doubling 2-cycle at u=5. Thus the anchor edge 9—16 reads *squared legs of the root*, while its neighboring extension 8—17 reads *a leg and hypotenuse of a child*. The fact that both tests share layer 25 does not make their registers interchangeable.

## 2. A general signed-edge-to-node transform, with sharp integral cost

Let d=2m+1. On labels 0,…,d mark the reflection i↔d−i. A signed edge bank a=(a_0,…,a_m) is encoded by P(X)=Σ a_i (X^i−X^(d−i)). Then
```
Q(X)=P(X)/(1−X)=Σ a_i Σ_(j=i)^(d−i−1) X^j .
```
The oriented edges become nested interval indicators, centered on the fixed node m of the new reflection j↔d−1−j. This is an integral isomorphism onto all symmetric node profiles of length d. Recovery is local: a_i=q_i−q_(i−1) on the first shore, with q_(−1)=0. It is still invertible mod 2, though reversal no longer carries a sign there.

If instead we keep only the Gram pairings with the interval indicators, the integral recovery cost is different. The overlap matrix has entries d−2 max(i,j). Differencing successive interval vectors produces disjoint two-point shells and the one-point core. The resulting Gram diagonal is (2,…,2,1), obtained by integral unimodular changes of basis. On only physical edges i=1,…,m the Smith factors are 1 and m−1 copies of 2, hence exact determinant 2^(m−1). Mod 2 all Gram rows agree: every even-parity bank is invisible to these pairings, even though the full node profile always recovers it. For d=25, twelve physical edges leave eleven binary directions invisible in the Gram read. The registered shells of arrivals 16,17,18 are the intervals [9,15], [8,16], [7,17], of widths 7,9,11. Nested second moments measure widths; adjacent node differences identify the actual selected edge.

## 3. Henriksson's local factor occupies two slots

At d=25 the Euler denominator in §3 is precisely the virtual edge 0—25 with weight 1 plus the first physical square-sum edge 1—24 with weight −t:
```
P_t = (1−X^25) − t(X−X^24).
Q_t = 1+X^24+(1−t)(X+⋯+X^23).
X^(−12) Q_t(e^(iθ)) = 2 cos(12θ)+(1−t)(1+2 Σ_(j=1)^11 cos(jθ)),
where X=e^(iθ).
```
In the last line the multiplier is e^(−12iθ). Dividing out the forced root at 1 puts the central node at 12 and leaves eleven interior positive Fourier modes, the same half-width (25−3)/2 as the dimension-25 sphere slice in §2. These are two exact realizations of the half-width. The graph overlap calculation gives a third realization of eleven, as a rank defect over F₂, not as the exponent in an analytic estimate.

The exponents (9,16,25) name the root edge at the 16-arrival and complement under the same reflection that encodes P_t. In the analytic construction they still serve different jobs: 9 is packet count exponent, 16 packet location exponent, 25 degree and cutoff exponent. Applying the edge transform recovers the signed local polynomial exactly, not the placement and global cancellation of prime packets. For a tournament-oriented proof this suggests keeping the signed shell differences alongside second-moment data, rather than expecting the latter to identify the chosen bank.
