# A shared row gives three equal blind channels in reciprocal-minor tests

Compared with [Euler's single shared pivot](https://github.com/eliottcassidy2000/math/blob/a52d45852898ee43c7c6b7ec73f8ce3af6c045c6/research/principal-unit-reciprocal-shared-pivot-bank-failure.md), fix two Haar coordinates x,y shared across the bank, in the first row of every anchored 2×2 interior. The N lower rows (z,w) are fresh and independent. All entries are 1+p^a times the coordinate in the sense 1+p^a x, and the 3×3 border is 1. Compare each determinant's valuation with its entrywise reciprocal's. Only these named minors are tested. **The probability none ever distinguishes is of order 1/N, not 1/(N log N), with three equally weighted mechanisms for every positive blind depth.**

Put c=1−1/p, C=2p^(−a−1), and
    A_r = c sum_{l=0}^{r−1} p^(−3l) + ((p−1)/(p+1)) p^(−3r).
Set r=min(v(x),v(y)). For unequal valuations let d=|v(x)−v(y)|. For equal valuations r let d=v(x−y)−r. Null coincidences can be omitted. Then the success chance given x,y is exactly C A_r p^(−d). For each r≥0 and d≥1 the three disjoint cases v(x)>v(y), v(x)<v(y), and v(x)=v(y) have the same joint mass c² p^(−2r−d). At d=0 the only case is equal valuations and its mass is c(1−2/p)p^(−2r). In particular the binary shared row has no depth-zero class.

## Proof of the conditional law

Use the [two-anchor calculation and first-cap law](https://github.com/eliottcassidy2000/math/blob/a834b8615c6d115e57c6c0346cb2290ebf2736c8/research/principal-unit-reciprocal-first-cap-generating-function.md). Write i=v(x), j=v(y), k=v(z), H(u)=v(u)+v(x−u). Eligibility is j+k≥i; on that set the conditional probability over w is C p^(2i−H(y)−H(z)). Indeed the two distinct centers of the w-residue are separated at valuation a+H(y)+H(z)−2i; two residue children witness unequal valuations.

If j≥i, all z are eligible and H(y)−2i=d. For k<i the contribution to E[p^(−H(z))] is c p^(−3k). In the high part z=p^i u, write x=p^i X for a unit X. The unshifted expectation E[p^(−v(u)−v(X−u))] is (p−1)/(p+1): the p−2 other residue classes have zero valuation sum, and the two exceptional branches each contribute c sum_{m≥1} p^(−2m). Including the p^(−i) mass and p^(−2i) weight gives the high term in A_i. If j<i, then z starts at depth i−j, H(y)=2j, and the same low/high calculation gives p^(−3(i−j)) A_j for the eligible expectation. Multiplication by p^(2(i−j)) gives the asserted answer. The first two positive-depth masses follow from independent geometric valuations. For the equal case, with v(x)=r, the set v(y−x)=r+d lies entirely at v(y)=r and has mass c p^(−r−d), giving the third copy. At d=0 exclude both residue classes 0 and X at scale p^r.

## Exact bank law and lattice phase

Conditional independence of the lower rows now gives the exact infinite sum
    F_N = sum_{r>=0} p^(−2r) [
          c(1−2/p)(1−C A_r)^N
          + 3 c² sum_{d>=1} p^(−d)(1−C A_r p^(−d))^N ].
The sequence A_r stays in a fixed compact subinterval of (0,1), so the d=0 part is exponentially small. For any t>0, along N=floor(t p^n), multiply by N and substitute d=n+h. Dominated convergence gives the strictly positive continuous limit
    L(t) = 3 c² t sum_{r>=0} p^(−2r)
                    sum_{h in Z} p^(−h) exp(−C A_r t p^(−h)).
For t in [1,p] the h≥0 tail is geometric and the h<0 tail is dominated by a geometric term times exp(−const p^(−h)); bounds are uniform. In particular F_N is Θ_(p,a)(1/N), and L(pt)=L(t). The phase is not constant: in log_p(t), the Fourier coefficients of the periodized kernel for fixed A_r equal Gamma(1−2πim/log p)/(log p) times (C A_r)^(−1+2πim/log p). The gamma factor has no zeros. If every nonzero harmonic of L vanished, the finite positive discrete measure on log_p(C A_r) mod 1 with weights p^(−2r)/(C A_r) would have only a constant Fourier mode, hence would be Haar, which is impossible because it has atoms.

The equal-valuation channel measures the cancellation in x−y, not an imbalance of valuations. Grouping failures by one individual valuation would miss it. Abstract-structures source routes: [marked overlap and shared corner mass](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [levelwise rank versus persistent lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [shell versus fine-unit separation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). This law is for local principal-unit charts, not an arithmetic shtuka or a theorem about the original deobfuscation source.
