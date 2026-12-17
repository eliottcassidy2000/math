# Heterogeneous precision for two roots is an exact prefix-code problem

In the [two-root sampling model](https://github.com/eliottcassidy2000/math/blob/753116cc9d98c3e91f71a750f44c8306f3da4e9d/research/project03-two-root-all-precision-binary-stall-and-noise.md), allow each physical time n_i its own extra precision a_i above clean. Denote by L_i the time modulus usable at that precision: p^(a_i+1) in the regular case and 2^max(1,a_i−B+2) in the dyadic stall, B=v_2(x+y)≥2. A read corresponds to the time cylinder n_i mod L_i. For a bank of N fixed reads its effective distance is exactly
```
N − max_n #{i : n ≡ n_i mod L_i}.
```
For unrestricted fresh physical times, a specified precision multiset can attain distance d=2e+h+1 **if and only if**
```
Σ_i 1/L_i ≤ N−d.
```
This prices precision separately from number of samples, as the [heterogeneous three-root collar](https://github.com/eliottcassidy2000/absolute-shtuka/blob/73b88c9f8a428089445bb20c036b734c8c7e0c2d/sources/project03-binary-five-read-sharp-heterogeneous-precision.md) does by inverse columns. The two-root theorem applies at all target precisions and does not impose a physical-time cap.

## Decoder and lower bound

Normalize the row at time n to (1,q^n), q=y/x. Two reads from disjoint cylinders have determinant valuation at most D+min(a_i,a_j); both precisions cover that loss. They recover the requested coefficient residues. A bank avoiding any such pair has pairwise intersecting cylinders. These moduli are powers of one prime, so the cylinders are nested and have a common time residue n. On all of them the same nontrivial coefficient change p^(t−1)(−q^n,1) is invisible at the specified individual precisions. Taking the largest such agreement set proves the distance formula.

For any placement the mean coverage of a uniform finest residue is Σ 1/L_i, so the maximum coverage cannot be smaller. Conversely let C=N−d and put L_0=p for the regular p-ary tree (L_0=2 in the stall). Use C disjoint copies of its L_0 clean cylinders. A finer cylinder at relative depth k occupies p^(−k) of a clean cylinder. Assign requests in increasing order of depth, each in an unused subtree of the appropriate size in these copies. When considering depth k, earlier requests have used an integer number of slots at that depth. If no free slot remains, the sum of requested weights already exceeds L_0 C, a contradiction. Forget the copy labels: then any finest time residue is covered at most once per copy. Each assigned cylinder can be represented by a distinct nonnegative time even if it was used in several copies.

## Optimizing total extra digits

In the regular case an extra digit is exactly one more level. For fixed total depth the sum of cylinder weights is minimized by depths differing by at most one: replace any pair k,l with l≥k+2 by k+1,l−1 to decrease that sum. This gives the minimum total precision budget by testing the two neighboring depths around the required average.

In the finite dyadic stall, the first useful depth costs B bits and subsequent levels cost one bit apiece. Choose m of the reads to use positive depth. The other N−m are clean, so the m refined cylinders have capacity 2C−(N−m) in clean-cylinder units. For each m>0 with positive capacity, find the smallest feasible total depth using the same balancing argument with each depth at least one, and add m(B−1) to convert depth to bits. Minimize over m, including m=0 when feasible. The infinite stall x=−y has no refinement.

For the one-wrong-reply budget (no flagged erasures) at a dyadic stall, the whole Pareto edge is explicit:
```
4 reads:  min(4B, 3B+2) extra bits
5 reads:  2B extra bits
6 reads:  0 extra bits.
```
With four reads the cylinders must be disjoint. Either both parity halves contain two refined pieces, or one parity is clean and the other is split into three pieces, at relative depths 1,2,2. Splitting all four into one parity would require at least four positive depths, costing at least 4B. For five reads the capacity is four clean-cylinder units. One refinement alone cannot save a whole unit of weight; two first-level refinements do, attaining cost 2B. Six clean reads balanced by parity give distance three.

For x=3 and y=5, B=3: the shortest four-read bank can use precisions (0,3,4,4) and physical times (0,1,3,7), costing 11 extra bits. The next points use six bits on five reads or no bits on six reads. These are results for this read model, not for the exact Lean premise.
