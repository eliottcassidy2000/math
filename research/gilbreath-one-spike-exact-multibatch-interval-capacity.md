# Exact batch tradeoff for the one-spike interval observer

[Euler's fully adaptive interval bound](https://github.com/eliottcassidy2000/math/blob/039776b3d0978e87f9008bdc1073d01039e89ab4/research/euler-gilbreath-one-spike-interval-budget.md) has an exact intermediate version. A bank has one unknown spike; the answer is its hot/cold mark. Let R be the number of cyclic runs when both marks occur, or zero for a constant bank. Interval queries are noiseless. With **two batches** the minimum worst-case number of reads is exactly
```
ceil((sqrt(1+4R)−1)/2),
```
between the fixed cost R/2 and fully adaptive cost ceil(log₂(1+R/2)). The result holds for arbitrary run lengths.

## The complete batch recursion

Let C_b(n) be the largest R for which every such bank can be decided with at most b batches and at most n total reports on every branch. Put C_0(n)=C_b(0)=0. Then
```
C_b(n) = max_(1≤k≤n) 2k[1+C_(b−1)(n−k)]    for b,n≥1.
```
Skipping a batch is allowed and cannot improve the maximum; one can always regard a shallower strategy as deeper with unused batches. More explicitly the same recursion gives the capacity for prescribed batch sizes by dropping the maximum and using the prescribed size at each layer, ignoring zero-size batches.

For the upper bound on capacity, the k first intervals cut the candidate circle at at most 2k places; their answer vector has at most 2k distinct values, since it is constant between consecutive cuts (also if no actual cut is made). At most 2k original marked adjacencies can have been separated by this batch. Every remaining marked adjacency is in one child's induced cyclic candidate order and still needs separation. With C=C_(b−1)(n−k), each child has at most C such remaining adjacencies; hence R≤2k+2k C. This reasoning does not assume that the cells for an answer vector are connected or that all answers are attained.

For attainability, if R≤2k simply read each hot run separately. Otherwise partition the R original runs into 2k consecutive cells having positive odd numbers of runs, each at most C+1. This is possible for any even R between 2k and 2k(C+1), by distributing pairs of runs. Number the cells 0,…,2k−1 and use the k arcs from cell j through cell j+k−1, for j=0,…,k−1 (with indices interpreted cyclically). Around the cells these report patterns flip one coordinate at a time: coordinates switch on in order, then switch off in the same order. All 2k answer vectors are distinct. Thus each leaf of this batch identifies its cell. Closing an odd-run cell cyclically merges its like-colored endpoints and leaves at most C runs; apply the induction hypothesis. An arc on a restricted candidate cycle is implemented by the corresponding physical interval or its complement: the known single spike makes the complementary answer exact. This also handles empty gaps between candidate sites.

For b=1 this gives C_1(n)=2n. For b=2, maximize 2k(1+2(n−k)) at k=ceil(n/2), yielding **n(n+1)**. For b fixed and n→∞ the exact recursion yields C_b(n)=(2n/b)^b+O_b(n^(b−1)). Indeed the degree-b term for a list of positive batch sizes is their product multiplied by 2^b, all earlier products have degree at most b−1, and this leading product is maximized by equal sizes up to rounding. Thus the exact b-batch worst-case cost behaves as (b/2)R^(1/b) for fixed b. At the opposite endpoint, one read per batch gives the fully adaptive capacity 2(2^n−1).

This uses the single-spike, noiseless interval membership promise. It does not extend the noisy [one-semicircle opening](https://github.com/eliottcassidy2000/math/blob/a12e04960ba27c10dca83f9c40b40b97e1feabe4/research/gilbreath-odd-semicircle-two-batch-law-all-circular-orders.md) or change the linear lower bound for balanced multi-spike equal-deck tapes. The tapes are still synthetic.
