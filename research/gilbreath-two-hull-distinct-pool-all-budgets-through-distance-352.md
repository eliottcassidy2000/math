# Distinct OR-pool budgets for the two hulls through distance 352

The [two-hull pooled-report model](https://github.com/eliottcassidy2000/math/blob/abf2780969af4fa4a9d8a209c5f3a0dcf343ab7c/research/gilbreath-two-hull-pooling-sharp-no-repeat-report-cost.md) has two exclusive sets A,B of size two and 26 common sites C. Each fixed report is the OR of a distinct subset of wanted sites. The output is the two hull rejection bits, not the individual divisor pattern. All hit masks occur at one common start with the through-199 wheel phase fixed, by the [347-mask theorem](https://github.com/eliottcassidy2000/math/blob/9027b8e807787d3ed09d86687d963deac16a698f/research/gilbreath-756-776-sharp-347-universal-mask-cap.md).

For required Hamming distance d, the minimum number of distinct reports is **2** at d=1. For **2≤d≤352** it is exactly
```
2d + max(1, 1+ceil(2(d−27)/25)).
```
Equivalently, with an overhead of r reports beyond 2d, the last attainable distance is 27+floor(25(r−1)/2), for 1≤r≤27. The first three endpoints are 27, 39, 52. The 2d+1 regime is the earlier result; beyond that threshold each extra report enables another layer of omitted pairs. This is a report-length result, with all physical input sites available.

## Reduce to named saturated comparisons

For every a∈A or c∈C, there must be at least d pools avoiding B and containing the indicated site. Compare the hit mask B with its union with that one site. Likewise for every b∈B or c∈C there must be at least d pools avoiding A and containing that site. These constraints suffice: whenever one hull's verdict flips, the mask with no hit on that hull is contained in the opposite exclusive block. A pool avoiding that block and containing one changed site in the flipping hull therefore separates the two masks. Mixed A,B pools do not help these constraints, so omit them.

Let there be d+i A-type pools (containing some A but no B), d+j B-type pools, and c common-only pools. Both i,j≥0 from the exclusive singleton tests, and by symmetry take i≤j. Write r=i+j+c for the overhead. Treat each A-type pool as a subset of the full 28-site A hull. It may omit each exclusive site at most i times across the group, and each common site at most i plus its coverage count in the common-only group. Thus its total omissions are at most
```
28i + Σ |common-only pool|.
```
Distinct common-only pools of count c≥1 have total size at most 26c−(c−1)=25c+1, since at most one is full. For c=0 the sum is zero.

If i=0, the A-type pools contain both exclusive sites. Their distinct omissions are subsets of 26 points. Among d such subsets there is at most one empty omission and at most 26 singleton omissions, so their total is at least 2d−28. For c≥1 this gives 2d≤25c+29≤25r+29, as required. If c=0 and i=0, the original constraints force every A-type pool to be full, impossible for d≥2.

If i≥1, use the full 28-point universe: at most one omission is empty and at most 28 are singletons, so the group costs at least 2(d+i)−30 omissions. For c≥1, since c≤r−2i we obtain
```
2d ≤ 26i+25c+31 ≤ 25r+31−24i ≤ 25r+29.
```
For c=0, 2d≤26i+30≤13r+30≤25r+29. The original two-full-pool argument rules out r=0 at d≥2. No assumption about overlap of actual prime windows was used beyond the stated CRT mask theorem.

## Matching upper bound by balanced omitted pairs

Fix r∈[1,27]. Use r common-only pools: the full C and the r−1 pools omitting one distinct common site. The corresponding coverage c_x is r−1 at those r−1 special sites and r elsewhere. In each of the A and B groups use the full hull and the 26 single-common-site omissions. Add
```
E = floor(25(r−1)/2)
```
two-site omissions. To do so, take a simple graph with E edges on the 26 named common positions, whose degrees differ by at most one. Such a graph exists: minimize the sum of squared degrees among E-edge graphs. If the degrees at u,v differ by at least two, some neighbor of u other than v is not a neighbor of v, and moving that edge decreases the objective. Its maximum degree is at most r−1 and at least r−1 vertices have degree at most r−2 (except r=1, when no low-degree vertices are needed). Indeed the total degree deficit from r−1 is at least r−1, and for r≤27 each nonzero deficit is one. Name the r−1 special sites on low-degree vertices. Then the singleton and pair omissions together miss each x at most c_x times in each hull group. This gives distance 27+E with exactly 2(27+E)+r reports. To reach an intermediate distance use any subset of the pair omissions, keeping the same r common-only pools. For 2≤d≤27 keep the full hull and just d−1 distinct singletons in each group, plus the common-only full pool. In each case the named constraints hold at the target distance.

The result is for wrong or erased *reports*, counted by d=2t+e+1. It does not permit dropping a wanted physical site. The graph balancing is the same elementary exchange behind the [balanced miss sets in the five-gram XOR model](https://github.com/eliottcassidy2000/math/blob/08c62da64a90aa56a0140759681c0f770da2de08/research/littlewood-gilbreath-sharp-fivegram-slot-ten-and-xor-fault-law.md), but the incidence constraints are ordinary OR, not XOR. No claim is made about distances above 352, the primality of the wanted sites, or Gilbreath's first failed fold.
