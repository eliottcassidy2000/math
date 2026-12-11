# Rule 30 rare ambiguity sites carry independent geometric depths

A marked extension of [the all-lag rule](riemann_rule30_first_column_ambiguity_poisson_all_lags_20261211.md), with the sharper overlap estimate from [Euler's two-column refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797005260886979). Let H(r) be the largest horizon w for which the first-column ambiguity event A_w(r) occurs, with H=0 when the first event fails. Positions are sampled from the same iid fair input.

If N2^(−w) stays bounded, the marked process of sites r in an N-window with H(r)≥w, retaining both H(r)−w and the w opposite-parity input bits closest to r, is within O(1/w) total variation of the following process: independent Poisson sites at each lattice position of intensity 2^(−w), with independent marks consisting of a geometric excess law Pr(J=j)=2^(−j−1) and an independent uniform w-bit word. In particular, for fixed integer j and N2^(−w)→λ,
```
Pr(max_(1≤r≤N) H(r) < w+j) → exp(−λ 2^(−j)).
```
The finitely many highest depths and their spatial locations therefore have a lattice extreme law, not a continuous Gumbel limit under integer centering.

## Sharpen the overlap bound

In the backward strip at separation 2d, the penultimate time column y forbids 10^(d−1) under joint survival. It also determines the *entire initial strip* when d≤w/2, since each interior column needs lookahead at most d from y and the right zero column. It determines all but d−1 of the w−1 driver bits (the lookahead at the driver column is d). Thus a possible y has at most 2^(d−1) completions into initial-state/driver data. Given A_w at the left end, the independent strip data have w+2d−1 bits before requiring the right zero boundary. Their conditional survival probability is at most 2^(−d) times the uniform probability that a length-w time word avoids the forbidden pulse.

In a chunk of length 2^d+d−1, count all 2^d candidate starts for that word. The mean count is one. Overlapping copies are mutually exclusive (the sole initial 1 would have to be zero in the other copy), whereas disjoint copies are independent. The second moment is at most two, so each independent chunk has a hit with probability at least 1/2. It follows that the conditional overlap is at most
```
C 2^(−d) exp(−c w 2^(−d))    (d≤w/2)
```
with absolute constants. The sum over d is O(1/w): substitute u=w2^(−d) and bound the sum of u exp(−cu) on its dyadic progression. At larger even lags the fresh-pivot bound gives a geometric tail; odd lags are pairwise independent. This proof keeps the fresh-pivot factor and the forbidden-word factor simultaneously.

## Stationary one-site marks and process approximation

The nested probabilities are Pr(A_(w+j))=2^(−w−j). Moreover conditional on any A_(w+j), the opposite-parity input bits are independent fair by the triangular pivot solution. This remains true for the marked w-bit word when both imposing A_(w+j) and requiring failure of A_(w+j+1): subtract the two exact one-site probabilities with the same uniform word factor. Consequently the excess-depth mark is exactly geometric, independent of the word at a single rare site.

To compare the whole marked process, first cap J at L=ceil(log₂ w). Treat each pair (site, possible capped mark) as a separate indicator and use the Poisson-process form of [Arratia–Goldstein–Gordon's dependency-neighborhood theorem](https://doi.org/10.1214/aop/1176991491). The neighborhood of any mark extends only 2(w+L) sites, since its input dependency is contained in that finite cone. Summing over marks does not multiply the error: the indicators at a site are disjoint categories whose total is 1_(A_w). The first error term is O(N(w+L)2^(−2w)); the second sums the original pair probabilities of A_w, whose normalized short-lag sum is O(1/w) as above. The extra lags allowed by the larger cone are independent for A_w. The third term is zero. In the independent approximation the category intensities exactly factor into location, geometric cap, and uniform word. Thus the capped process satisfies the same TV estimate independent of the number of mark categories.

Finally under either law the probability that any site has an excess beyond L is O(N2^(−w−L))=O(1/w). Remove the cap on both sides. Summing marks exceeding any given depth gives the displayed law for the maximum; negative fixed j is handled by shifting the base horizon. Thus the depth layers are not independent Poisson counts when kept as *nested exceedances*, but their increments by exact depth are independent thinnings in the limit. This concerns first-column dependence on one unknown extreme bit, not the full adaptive shield retreat.
