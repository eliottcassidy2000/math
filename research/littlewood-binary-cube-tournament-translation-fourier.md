# The parity-sheet tournament translation law on every binary cube

Extend the [FCC K₄ translation budget](https://github.com/eliottcassidy2000/math/blob/9ef8e16453b64167f8b20f8d015127a5ed11bdf9/research/littlewood-fcc-parity-tournament-translation-budget.md). On a labeled complete graph with sites V=F₂^r, N=2^r, let D(g) be the number of arcs changed by translating their endpoints by g. Then the minimum possible worst nonzero-translation loss is N²/4. Every optimizer has identical loss at all nonzero translations. At eight sites there are exactly 2,115,584 labeled optimizers, of two entirely different kinds.

## Exact harmonic characterization

For each nonzero direction d write f_d(x)=+1 if x points to x+d and −1 otherwise. Thus f_d(x+d)=−f_d(x), and choosing one sign on each d-pair specifies the orientation independently for each d. Let f̂_d(ξ) be the normalized Fourier coefficient against the character χ_ξ(x)=(−1)^(ξ·x). The shift identity forces its support onto ξ·d=1. Write
```
W(d,ξ)=f̂_d(ξ)^2,       c(ξ)=sum_d W(d,ξ).
```
Every row of W sums to one by orthogonality, and c(0)=0. Counting each unordered d-edge just once gives
```
D(g) = (N/4) [N−1 − sum_{ξ≠0} c(ξ) χ_ξ(g)].
```
Indeed the autocorrelation of each f_d is the sum of its squared Fourier coefficients times the characters. The average for g≠0 is N²/4: every nontrivial character sums to −1 on those g, and total spectral weight equals N−1. Equality between maximum and average requires all the losses to agree; Fourier inversion in the last display says exactly c(ξ)=1 at every ξ≠0. Thus the orientations that minimize the worst loss are precisely the ones with a doubly stochastic squared coefficient table indexed by nonzero d,ξ.

The allowed cells ξ·d=1 form a regular bipartite graph of degree N/2, so every set of rows has at least as many neighboring columns (count edges), and Hall gives a matching. Set f_d equal to the signed character assigned by the matching. This permutation table attains the optimum at every size. At four sites all sign choices on the two d-pairs are characters up to sign; there are two matchings and 2³ choices of signs, recovering the earlier 16.

## Eight sites: a complete dichotomy

For r=3, choose one character with ξ·d=1 and divide f_d by it. The resulting signs descend to a four-point quotient V/<d>. Of the sixteen sign rows on that quotient, the eight with an even number of negative signs are exactly signed characters. Each gives a single weight 1. The other eight have odd sign parity, so their four signed Fourier sums are all ±2 before dividing by 4. Each gives weight 1/4 on all four allowed columns.

A column touched by a spread row cannot contain any unit weight, and to fill its total 1 it needs all four of its neighboring rows to be spread rows. Any two distinct row directions in F₂³ share an allowed column (solve two independent binary equations). Consequently mixing the two types is impossible in an optimizer: one spread row forces them all. Conversely every all-spread selection is balanced. The all-unit selections are the perfect matchings, 144 by the following seven-row replay, and two signs per row:
```
P(d,U) = sum_{ξ=1,...,7, ξ not in U, popcount(d AND ξ) odd} P(d+1,U union {ξ})
P(8,U)=1
P(1,empty)=144
```
The exact count is 144·2⁷ + 8⁷ = 2,115,584. Thus the four-sheet 3+1 optimizer does not extrapolate as a unique orientation mechanism: an eight-sheet optimizer may assign all spectral mass to named frequencies one at a time, or distribute each matching's mass across four frequencies. Their observable translation losses are nevertheless identical (16 arc changes).
