# Pooled localization on five bands: no adaptive savings at any fault budget

For the mod-192 ordered chart the [interval-query computation](https://github.com/eliottcassidy2000/math/commit/a62d8a2e1f03a66bce9a8c8531a8f6a6f4cc38d2) found localization costs 3,6,…,33 through ten lies. In fact the exact cost is **3e+3+s** for every e lies and s marked erasures. The lower bound holds even for *arbitrary binary pooled reports*, not just intervals. The upper bound is the already proved [named-cut identification tree](https://github.com/eliottcassidy2000/math/commit/1953c91bb818cf47988a4bb6c67f5add82ce6dc6), which is permitted in the wider menu.

## Three-candidate adversary, with unequal budgets

If three remaining candidates have residual lie capacities a,b,c, exact identification costs a+b+c+2 binary reads whenever all three can be distinguished. For the lower bound, give the majority reply on these three candidates as long as all survive. At most one capacity is decremented per read. If the first elimination occurs at time t, the other two have total remaining capacity at least a+b+c+1−t. Separating two candidates with residual capacities u,v needs u+v+1 reads: even on an adaptive path the adversary can answer a separating query using any candidate's response as long as the other's capacity is not yet exhausted. Constant queries cannot help. Thus the total is at least a+b+c+2. For the upper bound, any query that splits the current set decreases the sum of residual capacities plus the number of surviving candidates by at least one under either reply; one remaining candidate ends the process. This gives the same bound as long as every surviving distinct pair can be separated by an available read.

With five bands, the first binary question has a side containing at least three bands. Return that side's answer and restrict to three bands with e capacities intact. The lower bound is 1+(3e+2). Erasing the first s replies adds s. This closes the all-budget pooled **localization** conjecture and does not close the distinct pooled **verdict** conjecture. In particular, increasing pool size beyond two can still help decide, but cannot save any binary reports for identifying the band.

## Fixed fresh localization: the extra all-span seam

The [fresh guard graph](https://github.com/eliottcassidy2000/math/commit/005f5c527d636899f51cf45f93c67ef468dab68b) uses just k boundary thresholds and a dummy for singleton reads. For locating any one of the k+1 bands, the exact number of distinct fixed pooled reports attaining distance D is
```
ceil((k+1)D/2),  for 1≤D≤k;
impossible,       for D>k.
```
Each adjacent pair forces degree at least D at its boundary; also the two extreme bands force degree at least D at the dummy, even when their verdicts agree. Every pair's report distance equals the cut size of its nonempty interval of thresholds. For D≥2, [Harary's D-connected graph on k+1 vertices](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) has exactly ceil((k+1)D/2) edges and every cut has size at least D. For D=1 arrange the k+1 vertices on the circle in boundary order with dummy last. On 2m vertices pair diametric vertices. On 2m+1 vertices pair i and i+m for i=0,…,m−1 and additionally pair 2m with m−1. Every vertex has a neighbor at cyclic distance at least floor((k+1)/2). Of an interval and its complement the shorter side cannot contain such an edge; it therefore has an outgoing edge. This proves the degree optimum even at D=1. All statements here concern *distinct pooled reports*, which can reuse physical labels.

For the actual four-cut chart the fresh fixed localization costs at D=1,2,3,4 are **3,5,8,10**, versus **2,4,6,10** for the verdict. The two extra reads at distance three buy localization; they are not extra physical prime labels.
