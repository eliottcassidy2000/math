# Exact fault distance of every anchor-star quartet bank

Extend the [full signed quartet distance](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4f0480e1b501ea4f64167bb6ab7d5e00bcf9f992/sources/split-witt-full-quartet-register-exact-fault-distance.md). On n names designate k≥1 anchors and read every unordered quartet containing at least one anchor, with the same two signed valuations per report. The bank size and exact distance are
```
size = binom(n,4) − binom(n−k,4),
distance = binom(n−2,2) − binom(n−k−2,2),
```
with binomial terms zero when the upper entry is less than the lower. This is an exact linear-code distance and is realized by split banks at p≥n. Thus signed readouts correct mixed faults iff 2t+e is strictly less than the displayed distance. The result does not minimize all possible sub-banks.

For one anchor this gives binom(n−1,3) reports and distance n−3. For two it gives distance 2n−7 using only O(n³) instead of O(n⁴) reports. For six names, one anchor gives 10 reports at distance 3, two anchors give 14 at distance 5, and the full bank gives 15 at distance 6.

## Proof

As in the full-bank result, use a symmetric rational array W of pair weights; a quartet symbol is zero exactly when its three pair sums agree. Vertex gauges W_ij=u_i+u_j have all symbols zero. Conversely, if all quartets containing even one fixed anchor a vanish, gauge away row a. For three other names i,j,l the remaining pair weights W_ij,W_il,W_jl then agree, so all off-anchor pair weights are one constant. This is another vertex gauge. Thus a nonzero codeword here really differs in its unrooted split depth data when the array comes from bracket valuations.

For the distance upper bound, take one nonzero pair of unanchored names if possible; it is seen precisely by the retained quartets containing that pair. If fewer than two unanchored names remain, the bank is full and any pair suffices.

For the lower bound use induction on n, with n=4 immediate. If no deletion that leaves an anchor has zero restricted word, sum the inductive bounds over deletions, using zero as the bound for a deletion leaving no anchors. Every quartet is counted n−4 times. For comparison, the single-pair word attaining the stated upper bound restricts to zero when either member of the pair is deleted; on all other deletions its restriction is either a distance-minimizing single pair or the empty register when no anchors survive. Thus the sum of all inductive lower bounds is at least (n−4) times the proposed distance.

Otherwise some deletion v leaves at least one anchor and a zero word. Gauge away the array off v. A quartet through v can distinguish exactly when the other three vertices span more than one color, where color is the value W_vi. If v is an anchor, all triples are available, and the full-bank star argument gives at least binom(n−2,2) differences. If v is not an anchor, available triples must meet the anchors. We may assume the bank is not already full, so n−k≥4. Merge colors into two nonempty groups, which does not increase the distinguishing set. Let m=n−1, u=m−k≥3, and let a≤m/2 be the smaller group size. If a' is its unanchored population, the number of recorded mixed triples equals
```
[a(m−a)(m−2) − a'(u−a')(u−2)]/2.
```
Since a'≤a, the subtracted product is at most a(u−a) for a≤u/2, and at most u²/4 otherwise. In the first range the resulting lower bound is a·k(m+u−a−2)/2, increasing in a. In the second range the lower bound is also increasing because a(m−a) is increasing up to m/2, and the two bounds join at u/2. The minimum is therefore at a=1 and is exactly the displayed distance. This proves the induction.

Finally an isolated p-adic collision of a named pair attains the single-pair difference over any p≥n. The binary-color lower bound was checked directly over 2,211 group-size and anchor-allocation choices through n=15. The result is about a noisy local readout, not an arithmetic comparison across primes.
