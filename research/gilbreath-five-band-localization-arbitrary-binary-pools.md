# Arbitrary binary pooling cannot improve five-band localization

The [paired-report replay](https://github.com/eliottcassidy2000/math/blob/a62d8a2e1f03a66bce9a8c8531a8f6a6f4cc38d2/research/gilbreath-mod192-paired-report-decision-localization-gap.md) observed that on the five bands of the 288-gap mod-192 fixture, pooling helps decide the guard but did not help locate the band for e≤10. The localization equality is exact for **every e and s**, even if a report may implement any binary partition of the five bands. The budget is 3(e+1)+s. This does not apply to reports with three honest outputs or side information given without a read.

## Lower bound without query restrictions

Erase the first s reports. On the first nonerased report, reply on a side with at least three candidates, and restrict attention to any three of them. Each has used zero lies.

On three candidates, answer each report on its majority side until the first candidate is eliminated. A report spends at most one of the three remaining error counters (initialized at e+1). Thus if the first elimination has taken q further reports, the two remaining positive counters sum to at least 3(e+1)−q. To distinguish a pair with remaining counters u,v needs at least u+v−1 additional binary reports: each separating answer can charge one unit to either candidate until the two have used up a total of u+v−2 additional lies, and an agreeing answer need not charge either. Thus the three-candidate tail costs at least 3(e+1)−1. Counting the first nonerased report and the erasures proves the lower bound.

The [ordinary named-label strategy](https://github.com/eliottcassidy2000/math/blob/1953c91bb818cf47988a4bb6c67f5add82ce6dc6/research/gilbreath-288-mod192-all-lie-and-erasure-budgets.md#band-identification-has-the-same-optimum) attains it using the four singleton boundary cuts only. These cuts are included in the paired menu through the exterior dummy. For a menu that omits these singleton reports the lower bound still holds, but this argument does not establish attainability. No closed form for the all-e pooled pass/fail problem is claimed here.
