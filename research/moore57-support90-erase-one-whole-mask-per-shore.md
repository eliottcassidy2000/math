# One whole named coverage mask per shore can be erased

In the [90-site Moore equality layout](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md), let X be the cross adjacency of the two 90-packet banks. The [two-margin linear decoder](https://github.com/eliottcassidy2000/math/blob/381cdd5113d9e5b2263ea058cc75dfc84a0fdaef/research/moore57-support90-grid-margins-linear-program-unique.md) uses each five-packet's named opposite-anchor coverage mask. Its uniqueness persists if **one entire mask on each shore is erased**, provided the total number of cross edges is supplied. This removes up to 90 binary coverage marks, while adding one scalar. If only one shore loses a mask, the full other shore already supplies that scalar. The true cross graph is still the unique nonnegative real solution.

The total is an appropriate separate input: it fixes the two omitted row sums by subtracting the observed row sums in each bank, and otherwise the erased row/column intersection is invisible to the remaining margins. In fact, without a total or an entry bound, increasing this one entry gives another nonnegative solution.

## Proof

Suppose a different nonnegative Y has the same remaining named masks and the same grand total. Every row and column has its true sum: the observed mask gives five times the corresponding sum, and the one missing sum per shore is recovered by subtraction. In particular any changed row or column has both increases and decreases. Thus at least two rows and two columns change.

Make the decrease graph on entries X>Y. At each changed packet whose mask was **not** erased, one increased five-block must have all of its anchors covered by decreasing blocks. Each distinct decreasing block shares at most one anchor with it, so there are at least five decreased edges there. Each bank has at least one nonerased changed packet, so both changed-bank sizes are at least five. Let k be the smaller size, ℓ the larger. There are at least k−1 nonerased changed packets on the smaller shore and ℓ−1 on the other. The former have at least two true same-sign packet neighbors, since their cross degree is their same-sign degree plus three. With at most 50 same-sign edges per shore, this gives k≤51 because the full same-sign degree sum is at most 100.

The ℓ−1 nonerased centers on the larger shore consume at least 10(ℓ−1) **distinct** pairs among the k packets. Remove three disjoint pair classes, as in the complete-mask proof, but keep the integer balancing term:
1. **Common support anchor.** Write 5k=45q+r, 0≤r<45. There are at least `45·binom(q,2)+rq` such pairs: this is the exact integer minimum of the sum of the 45 anchor binomial counts, since shifting one incidence between counts differing by two lowers the sum. No pair repeats by girth.
2. **Same-sign adjacency.** Among the k packets there are at least `max(0,2(k−1)−50)` internal edges: degree sum of nonerased changed packets is at least 2(k−1), and the degree sum over all k equals the number of incident edges plus the internal edge count. No adjacent pair shares a common neighbor.
3. **Common zero-packet.** A five-packet of same-sign degree a has 19+3a zero-packet neighbors. There are at least `25k−6` incidences with zero-packets even if the erased packet participates. Hence at least `max(0,25k−6−955)` distinct further forbidden pairs (use binom(d,2)≥d−1). These pairs neither repeat nor coincide with a support-anchor or adjacent pair.

Subtract these from binom(k,2) and then subtract 10(k−1). For all 5≤k≤51 the result is negative. Its maximum is **−1 at k=38**: there are binom(38,2)=703 pairs, the exact anchor balance removes 310, and same-sign edges remove at least 24. At most 369 can be consumed, but at least 370 are required. A continuous quadratic anchor bound does not close this case. Thus the nonnegative real feasibility decoder remains exact with the stated erasures.

## The asymmetric tradeoff, and the obstruction with two erasures each

The [one-shore nine-mask theorem](https://github.com/eliottcassidy2000/math/blob/7923db5424b832e0ef4f8fbb82daed7de76d0379/research/moore57-named-cross-packet-margins-nine-erased-packets.md) also gives a short asymmetric extension. If one shore loses one mask, and the other loses at most nine, supply the cross degree of each erased packet (or a grand total and all but one of the erased degrees on each shore). This is sufficient for exact reconstruction.

Indeed, for D=Y−X the errors M=D N−ᵀ and K=N+ D satisfy N+M=K N−ᵀ. With at most one unknown row of M and all column sums of D zero, 1ᵀM=0 forces M=0. Now K is confined to the missing columns, so K N−ᵀ=0 and independence of their named five-blocks forces K=0. Apply the full two-margin theorem. For one mask each the grand total supplies the missing degrees, giving a second proof of the first assertion.

The arbitrary-erasure promise cannot reach **two masks on each shore**, even with all degrees and the grand total. Pick any two disjoint true cross edges ij and i′j′ and erase those two row masks and two column masks. Subtract a small positive ε from the two edges and add ε to the other two corners ij′ and i′j. This is a distinct nonnegative real matrix with the same degrees and every retained mask. The genuine cross graph has such disjoint edges, since each packet has at least three cross neighbors. This is a counterexample to uniqueness of the real relaxation under arbitrary choices of those erasures; the perturbed real matrix is not claimed to be another Moore layout.

## How much of the pooled grid is needed?

Suppose r and c masks are erased, with r,c≤9 and all packet degrees known. Let A and B be the 45×r and 45×c named incidence submatrices at the erased packets. Both have full column rank. For two candidates agreeing on the retained data, let M_R be the residual rows of D N−ᵀ and K_C the residual columns of N+ D. The compatibility equation A M_R=K_C Bᵀ, with A and B injective, gives a unique r×c real matrix Z with M_R=ZBᵀ and K_C=AZ. Both sums of Z are zero, by the known degrees. The two candidates' pooled matrices N+ X N−ᵀ therefore differ by AZBᵀ.

Write V and W for the columns of A and B, respectively, with their last column subtracted and deleted. These have ranks r−1 and c−1. Then AZBᵀ=V K Wᵀ for the free top-left block K of Z. Choose r−1 anchor rows making V invertible on those rows, and c−1 anchor columns making W invertible there. It suffices to read precisely their (r−1)×(c−1) **pooled grid entries**, not the full 45×45 pooled grid. Equality of those entries forces K=0, hence equal full margins, and the original LP uniqueness theorem applies. Conversely the dimension (r−1)(c−1) is necessary to determine every compatible degree-preserving linear residual; every K can be realized as an unrestricted real corner perturbation. The dimension claim alone is not a lower bound in the nonnegative LP for r,c>2.

At 2×2, the repair is especially direct and sharp in the real decoder: choose one anchor lying in exactly one of the two erased positive five-blocks and one anchor lying in exactly one of the two erased negative five-blocks. Their pooled entry detects the degree-preserving corner switch above. For this erasure pattern one number, not 2,025, separates all compatible corner perturbations. In the actual grid the pooled entry is read by subtracting 32 from the corresponding row-to-column edge total.

## Check

```js
let best=-Infinity,w=[];
for(let k=5;k<=51;k++){
  const q=Math.floor(5*k/45),r=5*k%45;
  const common=45*q*(q-1)/2+r*q;
  const gap=k*(k-1)/2-common-Math.max(0,2*(k-1)-50)
    -Math.max(0,25*k-6-955)-10*(k-1);
  if(gap>best){best=gap;w=[];}
  if(gap===best)w.push(k);
}
if(best!==-1||w.join()!=='38')throw Error([best,w]);
```

The gain comes from carrying the named anchor counts through the integral balancing step, as in the contrast between [Gilbreath endpoint cuts and pooled widths](https://github.com/eliottcassidy2000/math/blob/e31625c813ffc57b8f04e982f969b3f0b51f7026/research/gilbreath-staggered-defect-reads-exact-wall-cut.md). This is a reconstruction statement about erased reports in an equality layout, not existence or a claim for two erased masks per shore.
