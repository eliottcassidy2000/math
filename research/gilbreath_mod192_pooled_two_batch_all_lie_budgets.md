# Exact two-batch pooled guard for every lie count

On the [mod-192 five-band chart](https://github.com/eliottcassidy2000/math/blob/5a03d52a254833717d983525c611286c3d57fe12/research/gilbreath-mod192-two-batch-pooled-three-lie-separation.md), one report reads the XOR of two normalized thresholds; repeated reports are allowed. Only the reported bits are faulted, and the task is to decide the verdict. **With e lies the exact two-batch price is floor(8e/3)+2.** More generally, with s marked erasures it is **floor(4(2e+s)/3)+2** for 0≤s≤e−1; the clean e=s=0 case costs two. This leaves larger erasure loads open here. [Fermat’s unrestricted adaptive price](https://github.com/eliottcassidy2000/math/blob/2ffac499329947fc1e487221356287676c6af9a9/research/fermat-gilbreath-mod192-pooled-alternating-square-all-faults.md) is floor(5e/2)+2+s.

## Reduce before scheduling

Fermat’s circular reduction works with batches as well as with individual queries. Merge the two exterior good bands to get four alternating vertices of a square. A circular interval on the square lifts to an allowed query on the original circle; conversely restrict any strategy on the original circle to one representative of the merged pair. Up to complement and constant queries, there are four singleton questions and two partitions into adjacent pairs. Every nonconstant question separates **exactly two** of the four opposite-verdict pairs.

For the final batch, if all four survive with residual lie budgets r_i, the exact length is Σr_i+2(s'+1), where s' is the number of erasures still allowed. Summing the four pair-distance demands proves the lower bound, because each question separates two pairs. For the upper bound use singleton questions at each vertex with multiplicity r_i, adding s'+1 to both multiplicities of one color. If at most three survive and both colors remain, the verdict is itself a circular-interval cut on the surviving vertices. The exact final budget is the largest surviving opposite-pair residual sum plus s'+1.

## Lower bound: a cheap first batch has a balanced all-survive reply

Set h=2e+s. Suppose a budget N is less than floor(4h/3)+2 and the first batch has k≤N queries. The adversary can give no erasures in the first batch. In the stated range N<4e+2, and the least opposite-pair distance is at most floor(k/2)≤2e, by the two-pairs-per-query identity. Any opposite pair at distance d≤2e has a first reply word leaving both alive with residual lie sum 2e−d: split precisely the d disagreement coordinates between them. The final batch needs at least h+1−d. In particular
```
N ≥ h+1+ceil(k/2).
```
Write B for the total number of adjacent-pair queries and a_i for the singleton multiplicities by vertex; k=B+Σ a_i. For any i, let i' be the other vertex of its color. The sum of the two opposite-pair distances involving i' is k−a_i+a_i'. If each distance is at least k+h+1−N then
```
a_i+B/2 ≤ k/2+(a_i−a_i')/2 ≤ N−h−1.
```
The required distance lower bound also holds for any pair at distance >2e: N≥h+1+ceil(k/2) implies k+h+1−N≤floor(k/2)≤2e. Respond in the majority direction on singleton queries. Split the replies to each of the two adjacent-pair types as evenly as possible. Each band then incurs at most a_i+B/2+1≤N−h≤floor(h/3)+1≤e, using s≤e−1. So **all four** survive on this particular transcript. Its total discrepancies across all four candidates are Σa_i+2B≤2k. The final-batch all-survive bound gives
```
N ≥ 2h+2−k.
```
The two necessary inequalities imply 3N≥4h+4, or N≥ceil((4h+4)/3)=floor(4h/3)+2, contradiction. For e=0=s, one allowed question never distinguishes the alternating verdict, so at least two are needed.

## Upper bound: balance the two adjacent-pair splits

Take k=floor((2h+2)/3) first queries, dividing them as evenly as possible between the two adjacent-pair types. Without first-batch erasures every opposite-pair distance is at least floor(k/2), while the total discrepancies of any first reply word, summed over the four vertices, are exactly 2k. If u replies are erased, each pair loses at most u from its first-batch distance, offset by the fact that only s−u erasures remain. For the all-four case, the discrepancy total instead becomes precisely 2(k−u), which also cancels the lost first-batch erasures in the final-batch formula. On every branch the total cost is at most
```
max(h+1+ceil(k/2), 2h+2−k) = floor(4h/3)+2.
```
This recovers 2,4,7,10 for e=0,1,2,3 with no erasures and proves the unbounded feedback-latency gap relative to fully adaptive schedules. The proof is not an assertion about persistent raw-label errors or an underlying prime law.

**Archive routes.** The [Harary pooled-cut chart](https://github.com/eliottcassidy2000/math/blob/005f5c527d636899f51cf45f93c67ef468dab68b/research/gilbreath-paired-report-distinct-bank-harary-frontier.md) motivates summing all pair distances rather than tracking a single closest pair. The [fixed native hinge classification](https://github.com/eliottcassidy2000/math/blob/a417c1a1697d1a908e5786795f6c9791d65dc436/research/project11_hinge_nine_raw_reads_three_phase_classification.md) distinguishes preallocated probes from branch-specific recombination. The [Walsh-section archive](https://github.com/eliottcassidy2000/math/commit/3dacf5b0db2479a0ff966df31e8d1c1a04a281eb) suggests balancing crossed adjacent partitions; the use here is a finite decision problem, not a descent argument.
