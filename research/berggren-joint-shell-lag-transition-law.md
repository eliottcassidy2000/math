# Synchronized rank-one Berggren clocks: the full two-time law across lags

The [distinct-twist independence theorem](https://github.com/eliottcassidy2000/math/blob/364a232d10585b5cead3b6616528958cebad8e21/research/gauss-berggren-twist-shell-joint-independence.md) gives exact one-time frequencies for a finite bank, but this deterministic system does not mix. Keeping the lag mark identifies what persists. This concerns the one-parent versus two-parent **shell type at two shell indices**, not overlaps of log-height waiting windows.

Let β≈0.62041545 be the common one-parent interval length, b=1−β, and θ_j the rationally independent shell angles of m distinct pointed rank-one twists. For a fixed integer lag h set a_j(h)=min(||hθ_j||,b), where ||·|| is distance to the nearest integer. Averaged over the starting shell, the entire two-time pattern distribution is the product, over j, of the following 2×2 joint mass matrices:
```
        at h:    one      two
at 0:   one    β−a_j      a_j
        two      a_j     b−a_j
```
Indeed the shorter arc (the two-parent interval) overlaps a shift of itself in length max(b−||hθ_j||,0), and the other three cells follow from the fixed marginals. At any lag, the number of switches across the bank therefore has the law of the sum of independent Bernoulli variables with probabilities 2a_j(h). The centered normalized shell bit in coordinate j has autocorrelation
```
ρ_j(h)=1−a_j(h)/(β b).
```
The normalized centered product indexed by any subset of twists has autocorrelation equal to the corresponding product of the ρ_j(h); this follows by keeping the named coordinate factors in the product distribution.

Now sample the positive lag h uniformly up to a growing bound, after taking the preceding starting-shell averages. The angles hθ_j become independent uniform circle points in the limit, so **the ρ_j(h) themselves have independent limiting distributions**. Each has:
* an atom of mass 2β−1 at the sharp floor −b/β;
* constant density 2βb on the interval (−b/β,1).

The atom comes from all circle distances at least b. The density follows because distance to the nearest point has density two on (0,1/2). Thus all clocks simultaneously attain their maximal switch probability 2b on a set of lag density (2β−1)^m. Conversely, for 0<ε<min(1,b/β), the exact density of lags with every |ρ_j(h)|<ε is (4εβb)^m. These are near-independent two-time laws, not an assertion that integer lags achieve exact independence. The mean of each autocorrelation over all lags is zero, but each individual clock has limsup 1 and liminf −b/β. Thus averaging lags gives independence, while taking the lag to infinity pointwise does not.

The order of averages matters: first average starting shell indices at a fixed lag, then average the resulting distributions over lags. Neither operation chooses a common real height cutoff or imposes the parent-child relation. Compare the separate [mean-square discrepancy law](https://github.com/eliottcassidy2000/math/blob/044845a780115bd52f21985b181f55795b0c9b35/research/berggren-shell-discrepancy-thinning-and-mean-square.md), which uses summation rather than pairwise correlation. A 400,000-point midpoint replay at the shared numerical β gave atom 0.240830 and mean correlation within 10^−12 of zero.
