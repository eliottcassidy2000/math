# A uniform additive repair bound with dirty surviving XOR reports

For t≥300 and e≥t+2, suppose exactly e first-bank reads are erased and the surviving reports may contain up to t lies. The clean lower bound e(t+1) still holds, while a single finishing batch of at most e(t+1)+t(t+1) suffices, uniformly in e. More precisely, if the nearest feasible word disagrees with b of the surviving reports, its batch bound is (e+b)(t+1). For e>t²−t the sharper bound e(t+1)+bt holds.

This uses the [all-erasure clean plateau](https://github.com/eliottcassidy2000/math/blob/6b5d3d4dec197b46ed8b46542be9e4b7c741c380/research/dark-circle-clean-plateau-all-erasure-counts.md). Choose the regular first bank large enough to satisfy that theorem for each erasure count from e to e+t, and the girth and cyclic cut hypotheses up to t+e+t. All e actual erasures are already spent in this model.

## Promote just the base's disagreements

Pick a nearest feasible word x, and call its b disagreements S. Treat S as additional *virtual erasures*: its edges were physically queried and will not be reread. All remaining reports agree with x. Every candidate for the original transcript is a candidate for this clean virtual ledger, since discarding reports cannot increase its used lie budget. The clean plateau yields the bound (e+b)(t+1) using fresh pairs; these suffice for the original history too. A clean erased matching gives the inherited lower bound. This simple argument works for any supplied feasible base, and choosing a nearest one minimizes b.

## Restore the marked disagreements only in the separation inequality

For e>t²−t, the private-branch lemma of the plateau proof bounds the varying support U of the virtual ledger by 2(e+b). It contains every true erased endpoint and has size at least e+b+1 by the induced erased forest. However, in the final fresh graph use the **true** erased degree a_v, not the inflated virtual one: request t+a_v at each v∈U, adding one incidence if needed for parity.

For any two candidates x₁,x₂ of the original history, put D equal to their difference set, taking each relative flip from its smaller shore. Write c₁,c₂ for their discrepancies against the original surviving transcript. By Hamming triangle inequality, c₁+c₂≥|δ_live D| where live now means the physical nonerased bank edges, regardless of the reports on S. The union of that physical live graph and the fresh graph has degree at least 2t+1 at each varying label. It suffices that the union has cut ≥2t+1 at all candidate differences: then the fresh cut exceeds the sum 2t−c₁−c₂ of residual lie allowances.

The sparse-realization argument of the clean plateau applies unchanged with e+b as its support parameter: the fresh degree sequence has minimum t, maximum at most 2t+2, and even total at least t(e+b+1). Its switching probability bound depends only on these degree bounds and the forbidden first-bank edges. The largest difference has size at most twice the largest plausible virtual shore, so precisely the same subset union bound supplies a fresh realization with no overly dense difference supports. All physical live edges on each such support form a forest by girth. Thus the same joint-cut inequality works with S restored even though they were omitted for locating the support.

The batch size is at most ceil((t|U|+2e)/2)≤e(t+1)+bt. The nominal read overhead is independent of the number of erasures. This does not assert the exact dirty optimum, and requires the erasures to occur in the first bank, not in the finishing batch.
