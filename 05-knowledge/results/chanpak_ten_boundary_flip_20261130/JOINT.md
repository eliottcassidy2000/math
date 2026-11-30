# Three small widths screen an eleven-vertex contraction

Let a marked vertex of an eleven-vertex tournament represent a transitive homogeneous module of width one. Replace it by an ascending block of width two or three, and call the resulting ordinary Hamilton counts $H_2,H_3$. The [ten-boundary rigidity theorem](../artin_zeckendorf_aliquot_level11_20261130/GATE_WIDE.md) requires a candidate endpoint for $E_{61}=2^{60}(2^{61}-1)$ to have
\[
 H_w=2s^2 4^w-s2^w+e,\qquad e\in\{-1,1\},\quad s\in\{1,2,4,\ldots,512\}.
\]
This note uses only the three small-width readings to screen the **actual marked tournaments**, independently of the later-width factorial obstruction. The same exterior arc and the same mark must work on both sides of a putative flip.

## Every passing contraction must be strong

For any positive integral $s$, the three prescribed readings have gcd one. Indeed the first is odd and coprime to $s$, while the successive differences are $2s(12s-1)$ and $4s(24s-1)$. The factors $12s-1$ and $24s-1$ are coprime. A strong component outside the one containing the mark retains its Hamilton count as an independent factor at every width. If that component were nontrivial it would have a directed triangle, hence at least three Hamilton paths by the positive cycle-packing formula. Thus if the contraction were reducible, at least one exterior singleton strong component could be removed without changing any of the three readings. This would give a ten-vertex contraction with exactly the same triple, excluded individually for both signs by the previous [width-one-to-three census](../artin_zeckendorf_aliquot_level11_20261130/GATE_WIDE.md#three-width-samples-eliminate-nine-boundary-vertices). This also rules out the possibility that the marked component is itself a singleton.

The minimum height of a strong eleven-vertex tournament is 225, and the maximum height on eleven vertices is 95,095. These bounds leave precisely $s=8,16,32,64$. The strong minimum comes from the [strong tournament lower bound, THM-4744](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md), and the census entries are in the [level-resolved order-eleven tables](../path_spectrum_two_angles_metagraph_20261106/data/census_11.txt.gz).

## Enumerating only the needed eleven-vertex classes

Every strong tournament on eleven vertices admits a strong ten-vertex deletion. Enumerate the ten-vertex parents once up to isomorphism and take all nonconstant one-vertex extensions. For a fixed parent the Hamilton count as a function of the ten contact bits is quadratic. Removing the new vertex from any Hamilton path leaves a nonempty left part and a nonempty right part, or just one part at an end. The endpoints of these parts contribute at most one contact bit each. A single subset DP on the parent therefore supplies all 1024 readings. Retain only the eight possible width-one values, then canonicalize with nauty. [Quadratic insertion and strong deletion](../chanpak_63_group_actions_20261129/GROUPS.md)

For each retained class, the same quadratic table at that order gives $H_2$ at every vertex by inserting one transitive twin. For a width-two survivor, insert another transitive twin to obtain $H_3$. To count actual arc pairs, use the endpoint fragment counts to compute $H_1$ after each reversal in each lower class. Retain a strong upper class, and test both sides with the same marked vertex disjoint from the flip. The pair counts are labelled arc and vertex choices on one representative of each lower isomorphism class. This convention determines multiplicities and does not affect existence.

## The census and the unique near miss up to converse

**FINITE-EXACT.** Among strong eleven-vertex contractions there are 450 boundary arc choices that match the first pair of counts. No choice of a common mark makes the same arc match at width two. Individually, 32 marked endpoints pass widths one and two; none passes width three. Counts in the two sign columns are given as lower / upper.

| Scale $s$ | Strong classes at width one | Strong-to-strong arcs matching width one | Individual marks passing width two | Individual marks passing width three |
|---:|---:|---:|---:|---:|
| 8 | 50 / 18 | 0 | 0 / 0 | 0 / 0 |
| 16 | 444 / 429 | 16 | 0 / 0 | 0 / 0 |
| 32 | 6,708 / 6,219 | 112 | 4 / 10 | 0 / 0 |
| 64 | 38,567 / 37,556 | 322 | 12 / 6 | 0 / 0 |

There is a **global two-width exclusion**, even if one or both contractions are reducible. For the plus sign, $\gcd(H_1,H_2)=1$ already: $18 H_1=(12s-1)(12s-2)+16$, whereas an odd common divisor must divide $12s-1$. Thus outside a reducible upper's marked component there are only singleton components, one of which is a source or sink. Removing it gives an order-ten marked solution to the upper width-one and width-two tests. All such order-ten solutions are strong, since the [order-nine two-width census](../artin_zeckendorf_aliquot_level11_20261130/GATE_WIDE.md#three-width-samples-eliminate-nine-boundary-vertices) has six lower marks and no upper marks. There are eight order-ten upper marks, two with scale 16 and six with scale 32. Adjoining a singleton source or sink to each gives zero exterior arcs reaching the required lower even at width one. This also covers all smaller scales, since the earlier census included them, and larger scales exceed the eleven-vertex maximum.

Now take the sixteen strong upper marks passing two widths and permit every exterior arc reversal, including reversals giving a reducible lower. Exactly two such arc and mark choices give the lower target at width one. They are converses and both fail the lower target at width two. Here is one in gentourng upper-triangle coordinates on $0,\ldots,10$, where 1 means the smaller label beats the larger:
~~~
upper: 1010000000011000000010000000100100101000010010000011000
boundary arc: {3,4}       module mark: 8
~~~
The converse survivor has upper word `1010000000010100000000001000110000000000101001010100111`, arc $\{6,8\}$ and mark 2. The permutation with image list $(10,9,7,8,6,5,4,3,2,0,1)$ takes the reversal of the first tournament to the second, preserving the marked data. The counts at width one are $8127,8129$. At width two they become **31,165 and 32,641**, against the target **32,639 and 32,641**. All other upper marks matching the first two widths have already lost the lower first reading on every eligible flip.

The boundary permutation gap formula gives the exact subsequent gain along this lone converse pair:
\[
 H_w^+-H_w^-=64-583\,2^w+224\,3^w+108\,4^w,\qquad w\ge1.
\]
For the lower tournament the coefficients of $(1,2^w,3^w,4^w)$ are $(-277,-1495,2718,810)$; for the upper they are $(-213,-2078,2942,918)$. The gain increases strictly for $w\ge1$, since $448\,3^w>583\,2^w$ and the $4^w$ difference is positive. Thus the cancellation giving a gain of two holds exactly once.

The [level-11 Hecke norm](../artin_zeckendorf_aliquot_level11_20261130/COLOURS.md) gives a precise check on a proposed correction. In ordinary path units the width-two deficit is $1474=2\cdot11\cdot67$. This cannot be $Q(x,y)=x^2+xy+3y^2$: modulo two, $Q$ vanishes only when both coordinates are even, so its nonzero values have even 2-adic valuation. In *half-gain* units the exact same discrepancy is $737=Q(10,13)$. This arithmetic identifies the normalization in which a single norm-valued correction could fit. A tournament operation delivering that correction while preserving the other readings remains open.

The enumeration processed all 9,355,949 strong order-ten parents. The eight canonical width-one totals above agree independently with the previously archived census over all 903,753,248 order-eleven tournaments. The second and third readings and the one-arc incidence are additional data. The [replay program](JOINT.cpp) prints each lower and upper survivor count, the individual third readings, both witness words and both gain polynomials.

## A fourth-width diagnostic

There is an independent way to see exactly how a hypothetical three-sample alias would have to break. For a fixed boundary put $B_k$ equal to the number of ways to place the boundary vertices into ordered outside path segments for exactly $k$ nonempty visits to the marked transitive block. Such a segmented word has two end segments and $k-1$ internal nonempty directed paths from lower vertices to upper vertices. Permutations of the internal segments act freely, so $(k-1)!$ divides $B_k$. For width $w$, distributing the labelled block vertices onto the $k$ occupied gaps gives $k!\,{w\brace k}$ possibilities; within each gap their order is forced. Hence
\[
 H_4-6H_3+11H_2-6H_1=4! B_4\equiv0\pmod{144}.
\]
The required Euclid–Euler sequence gives $48s^2$ on the left, congruent to 48 modulo 144 for any dyadic scale. Thus a first-three alias must miss the fourth target by $-48\pmod{144}$ and by at least 48 in absolute value.

The first three formal constraints are compatible with the factorial condition: the alternative expression
\[
 e+8s^2-(s+12s^2)2^w+8s^2 3^w
\]
agrees at $w=1,2,3$ and differs at $w=4$ by $-48s^2$. It has $B_1=8s^2-2s+e$, $B_2=12s^2-s$, $B_3=8s^2$, and all higher $B_k=0$. These are nonnegative and satisfy $(k-1)!\mid B_k$. This formal example explains what the physical tournament search tests beyond the elementary divisibilities.

## Reproduction

A C++17 compiler, nauty, and its generator `gentourng` suffice. The input to the final command consists of exactly the candidate classes produced by the first pipeline. The ten-vertex parent stream can equivalently be split into disjoint `res/mod` shards and their candidate outputs concatenated before the merge.

~~~sh
c++ -std=c++17 -O3 -I/opt/homebrew/include -L/opt/homebrew/lib JOINT.cpp -lnauty -o /tmp/ten-joint
gentourng -cq 10 | /tmp/ten-joint --stream > /tmp/ten-joint-candidates
/tmp/ten-joint --merge < /tmp/ten-joint-candidates
~~~
