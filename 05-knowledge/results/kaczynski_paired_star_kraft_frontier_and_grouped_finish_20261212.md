# Paired-star proposal trees: a Kraft barrier and a closed grouped finish

2026-12-12. Follow the [paired-star physical decoder](hadamard_crt_phase_exact_91_paired_star_decoder_20261212.md) and [Hadamard's exact interval compiler](hadamard_crt_phase_paired_star_interval_decoder_many_exact_sizes_20261212.md). The results below separate an analytic obstruction to the entire alphabetic architecture from a constructive last-stage case where volume is almost sufficient.

## An alphabetic obstruction at linearly many sizes in each dyadic block

Read r phase bits individually. Then follow any binary threshold tree that proposes the first discrepancy or the sentinel (its leaves are in alphabetic order). Allow *arbitrary* further binary questions after the proposal. Write B for the allowed number of postscan probes. Necessarily
```
          Σ_(m=1)^r 2^t(m) + 8 ≤ 2^B ,
        t(m) = min{t≥0 : m+t ≤ 2^t}.
```
At recorded leaf i<r, the state contains the one-error candidate {i} with one lie left and all r−1−i pairs {i,j}, j>i, with none. These candidates follow the same truthful proposal transcript and have remaining volume m+t, where m=r−i. The sentinel has allowance two and at least one zero-allowance singleton from the sibling of its last right turn, hence needs at least three further binary reads. Apply Kraft to the proposal leaf lengths, each bounded above by B minus its necessary finish length. This proof does not assume any restricted star queries for the finish and does not charge a separate verification probe.

For r=α2^j with α in a fixed compact subinterval of (1/2,1), the left side above is
```
          (α−1/3) 4^j + O(j 2^j).
```
Indeed the number of m with t(m)=u≥1 in a complete band is 2^(u−1)−1, and the lower complete bands below j contribute 4^j/6+O(2^j); the partial band has r−2^(j−1)+O(j) indices. The usual two-lie sphere bound has postscan capacity 4^j/4 for fixed α in (1/2,1/sqrt(2)), and 4^j/2 for fixed α in (1/sqrt(2),1), since its volume is (r+B)^2/2+O(r). Therefore this whole scan-propose-finish architecture fails to attain the sphere bound whenever α stays in either of the open intervals
```
                   (7/12, 1/sqrt(2))  or  (5/6, 1).
```
Uniformly on compact subintervals the conclusion holds for all large j. Unlike the unrestricted positive-slack obstruction, this is a lower bound on the specified architecture, not on all subcube strategies.

## The exact grouped finish when the zero center is gone

Use the usual state (a,b,d,e,f): a clean side indices carrying only a pair, b carrying only a singleton, d carrying both, zero-center allowance e and corrected-center allowance f. For e<0 and f=1, permit a query to choose any collection of side-index groups without distinguishing the two candidates inside a double group until that group is identified. Then a finish in t≥1 reads is possible **if and only if**
```
             a+b+2d ≤ 2^t−1−t,    d ≤ 2^(t−1)−t.
```
Consequently when both tests hold, the first one is the unrestricted sphere condition; no search over finishing trees is needed to certify that depth.

Proof: an agreement subcube leaving the pivot coordinate free can retain any union of groups together with the surviving center (answer YES), putting its complement on NO. On all YES responses the center still has allowance one. At the first NO the center becomes clean and the groups put on NO are also clean. If j probes were available before that NO, the offloaded groups can have total weight at most 2^(j−1)−1, using one outcome for the now-clean center. Count weight one for a singleton group and two for a double. Conversely any collection up to this weight can be decoded in j−1 reads: give each double a pair of sibling leaves in the binary answer tree, use any remaining leaves for singles and center, and ask group membership at internal nodes (reverse the answer polarity if the center is on the other side). The within-double final read is the pivot singleton. Thus each j=t,...,1 supplies one bin of capacity 2^(j−1)−1. Bin packing with item sizes one and two is possible exactly when the total weight fits and the doubles fit the sum of integer half-capacities: assign the doubles first, then fill the remaining slots with singles. These two sums are the displayed bounds. Necessity follows by following the all-YES transcript while the center is live; any groups not offloaded would stay ambiguous. This is an exact result for grouped questions, not a claim that pivot-splitting can never further help.

## New finite exact band

I independently ran the preceding-bound interval DP beyond the published r≤120 table. It finds sphere-attaining physical constructions for every **r=121,...,136**, with exact totals **135,...,150**. It rejects sphere length throughout **137,...,160** for the scan-then-threshold proposal architecture, even permitting every legal subcube in the star finish; this rejection is not an unrestricted lower bound. The finishing menu is exhaustive: fixing no side coordinate to one keeps complete blocks (optionally split by fixing the pivot), fixing a single side coordinate to one selects only that block, and fixing two such coordinates gives a constant NO. Constant tests can be discarded under worst-case noise.

Reproduce with the [published interval compiler](hadamard_crt_phase_paired_star_interval_decoder_many_exact_sizes_20261212.md) by replacing its length sweep with r=121,...,160. In an independent representation I stored the lengths of the previous-bound strips rather than the old endpoints. At [l,u], branching at p sends (b,d,e) to (b,u−p+1−[u=r],max(−1,e−1)) on the left and (p−l,d,e) on the right. At a real leaf i the star is (r−1−i−d,b,d,e,1). Prefix volume uses b+d clean one-error alternatives. All these data are integers, and the search tries all pivot thresholds, not just the balanced block splits.

## Archive draws

- [Tournament symmetry oscillator](https://github.com/eliottcassidy2000/math/commit/95aadf7692604a67f669a40210baba9a0fb515ed): isolate the options born at each rung; the clean double groups consume only sibling-pair capacity.
- [Cyclotomic kernel cells](https://github.com/eliottcassidy2000/math/commit/263782d24b0e4ab12f0c980d2b56737e12419a1b): test a capacity obstruction on a whole shell rather than the most expensive individual cell.
- [Frankl matching clean banks](https://github.com/eliottcassidy2000/math/commit/6447404f0caea02a2c89d46198881d30721fe532): keep the two branches of a paired witness together until the membership test has located their common side index.
