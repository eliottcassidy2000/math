# Sharp first-rung budget for two covered shores through half-excess

[Euler's two-covered-shore defect bound](https://github.com/eliottcassidy2000/math/blob/2b6cf45e3c59c474497108209a9838a0ce479ae5/research/gilbreath-first-cross-rung-two-covered-shores-defect-bound.md) uses the excess of the cross stars at cut demand 2s−1. One further constraint makes the whole band exact: **positive internal omissions at cross leaves may occur on only one shore**.

Let the two shores have equal even size s≥8, let every vertex be cross-covered, and count X=s+t cross edges. For ceil(s/3)≤t≤s/2, write W=3t−s. The sharp maximum D of omitted internal edges is
```
floor(3W/2)                   if 2W≤t,
(W+t)/2 − (t mod 2)           if 2W≥t.
```
The overlap at 2W=t has t even and the two formulas agree. Thus the exact cost within this covered class is s²+t−D. In particular **the entire band through t=s/2 costs at least s²**, extending the 3s/7 exclusion. At s=10 and t=5 the cost is 101; at s=12 and t=6 it is 144. This does not exclude banks with cross-isolated vertices, or t>s/2.

## Extra constraint and sharp bound

Let c denote cross degree and u internal omission degree. The mixed two-site inequality is u(a)+u(b)+1≤c(a)+c(b)−2·1_(ab queried). Cross-degree-one vertices exist on both shores as t<s; they have u≤1 and no cross edges between them. Their mixed tests force any positive leaf omission degrees to live on just one shore, say B.

For high vertices c≥2, let L_A,L_B be their excess sums of c−2 on the individual shores and H the number of high-high cross edges. Then L_A+L_B+H=W and the number of high vertices on A is t−L_A.

Partition the leaves by their high neighbors. A high-center group with at least one positive leaf can occur only at a center on A. Write d=c−2. By the cut involving the center and that leaf, u(center)≤d−1; at most d+2 leaves have u=1. The group therefore contributes at most 2d+1. An inactive group contributes at most d. A high vertex without leaves contributes at most d+1, and the number of those leafless vertices is at most H by counting high-high incidences. The active center groups have d≥1, so their number is at most min(L_A,t−L_A). Consequently
```
2D ≤ L_A+L_B+H + L_A + min(L_A,t−L_A)
   ≤ W + min(2W,t).
```

**Why odd t loses one omission in the upper band.** Suppose 2W≥t, t odd, and 2D=W+t. Every step is tight, so the leafless-vertex count equals H. If H>0, that equality forces all high-high edges to join leafless cross-degree-two vertices. Each must have u=1 to attain the group bound, but a queried edge between two degree-two vertices requires u(a)+u(b)≤1. Hence H=0. Also L_A≥ceil(t/2), and equality in the active-count bound makes all t−L_A high A vertices active. Each then has u=d−1, while all A leaves have u=0. The A omission-degree sum is 2L_A−t, odd, impossible in a simple graph. Since W+t is even, two more degree units must be lost.

## Exclude a much longer covered interval from the global optimization

The larger-t proof of the upper bound, including the parity bonus, used only t<s and not t≤s/2. Thus whenever 2W≥t, the covered bank still costs at least s²+s/2−t+(t mod 2). If M is the exact saving in the [minimum-cross class](https://github.com/eliottcassidy2000/math/commit/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e), no fully covered bank improves it for t≤s/2+M, or for t=s/2+M+1 when t is odd and t<s. The possible improvement window among fully covered banks is therefore only O(√s) wide near t=s, apart from the still untreated range t≥s. We do not assert the bound is attained above t=s/2.

## Attaining constructions

Put x=min(W,floor(t/2)). Build cross edges as vertex-disjoint stars, with t−x centers on A and t−(W−x) on B. Assign degrees two or three to the A centers, exactly x of degree three. Give the B centers total degree excess W−x over two, using degrees two or three except in the case s=2t and t odd, when one B center has degree four. These allocations are possible: x≤t−x and W−x≤floor(t/2) except for that odd endpoint, where B needs one extra unit. The prescribed leaves on each shore exactly fill the other shore's star sizes, using W=3t−s.

Keep A internally complete. On B assign omission degree one to each leaf of a degree-three A center, and degree d=c−2 to each B center. All other vertices have omission degree zero. Their degree sum is 3x+(W−x)=W+2x. If odd, lower one unit degree to zero. Realize the result by a matching on the selected vertices if all are unit degrees. In the special degree-four case, first join the degree-two vertex to two unit vertices and match the rest. This realizes exactly the stated D.

Mixed two-site cuts pass: a retained cross from a degree-three A center to a marked B leaf has cross count two, and one from an A leaf to a B center of degree c_B has cross count c_B−1=1+u_B before any rounding. Other queried pairs and all nonedges pass directly from their degrees. For the opposite orientation, cross count is X minus that of the first cut, at least X−7≥4 since s≥8 and t≥ceil(s/3); this covers even the degree-two omissions. For larger relevant cuts, the complete internal shores contribute at least 3(s−3)+(s−1). Losing D≤s/2 internal reads still leaves 2s−1 or more. These checks establish the true cut constraint, not merely the two-site relaxation.

## Three archive lenses

- [Square-sum affine port rigidity](https://github.com/eliottcassidy2000/math/commit/d77e7779416f6d7de7028e93ba184b9533d6043f) distinguishes balance conditions from realizable marked port matchings. Here a matching with one possible degree-two exception realizes every capacity count after an exact parity correction.
- [Young staircase to five-rank forest transfer](https://github.com/eliottcassidy2000/math/commit/98da45421351b783109ad728956f36ca15505d62) separates several constraints into named forest charges. The cross graph here is actually a forest of two- and three-leaf stars, with one explicit exception.
- [Signed Collatz articulation tables](https://github.com/eliottcassidy2000/math/commit/994a9358ed58987dd54c83d22843649e0f8fcb0f) show why a capacity graph must be realized with its individual marks. Here the actual graph realizes the read bound, with no claim about the original prime row.
