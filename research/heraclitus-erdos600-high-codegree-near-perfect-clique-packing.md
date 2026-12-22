# Erdős #600: a bounded-gap extremizer forces near-perfect packings of very high-codegree nonedges

2026-12-22. Extends [Neményi's cluster-cover reduction](https://github.com/eliottcassidy2000/math/blob/b095e45cd9f2fac91dee23c89973483853c8a9f7/research/nemenyi-erdos600-cluster-cover-two-thirds-gap-bounded-codegree.md) and [Gauss's bounded insertion transversal](https://github.com/eliottcassidy2000/math/blob/9828fb8dc836a105abd10c5d7d21c41c3ad5be04/research/gauss-erdos600-bounded-augmentation-transversal-and-codegree-dichotomy.md). Both identify high-codegree nonedges as a remaining sector; this sharpens the required size and depth of that sector. Not an exclusion of it.

Write F_b(n) for the extremal edge count, G a cap-b triangle-covered host, m its edge count, g=F_(b+1)(n)−m, and δ,Δ its minimum and maximum degree.

## 1. No degree-ratio assumption: a general private-page deletion budget

Choose a minimum-degree vertex w and a distinct maximum-degree u (if regular any distinct pair). Delete w and every edge whose sole page was w. The latter edges were already in no triangle after deleting w, so deleting them causes no cascade. There are at most b δ/2 of them, since the link of w has maximum degree b. The surviving u loses at most b+1 edges: if u was adjacent to w it loses uw and at most b link edges of w incident with u, otherwise none. Put a nonadjacent twin of u in the retired slot. All old retained edges gain at most one page, twin edges inherit exactly the corresponding old page counts, and the order is unchanged. Thus
```
g ≥ Δ − (1+b/2)δ − (b+1).
```
For b=1 this is the earlier same-order degree bound; here the proof works for arbitrary b even with adjacent donor and victim and arbitrary one-page edges. In particular a small gap and large Δ force near-regularity without presupposing it.

## 2. Very high-codegree graph and independent-set bound

For integer T>b let Q_T have edge xy iff the ambient codegree c_G(x,y)≥T. Such pairs are necessarily nonedges in G. For any independent set Y of Q_T with y=|Y|>0, count pairs of Y-neighbors at every ambient site:
```
(T−1)y(y−1) ≥ Σ_w d_Y(w)(d_Y(w)−1)
            ≥ δ²y²/n − Δy.
```
The second inequality is Cauchy-Schwarz and δy≤Σ_w d_Y(w)≤Δy; no ambient regularity or assumption about pairs outside Y. Therefore whenever T−1<δ²/n,
```
α(Q_T) ≤ floor((Δ−(T−1))/(δ²/n−(T−1))).
```
In particular take T=1+floor(δ²/(2n)) if it exceeds b. Then α(Q_T)≤2nΔ/δ². A maximal matching in Q_T leaves an independent set, so it covers at least n−2nΔ/δ² vertices. This is more than a matching of size Ω(√m): its pairs need codegree on the order of δ²/n, which diverges in dense extremizers.

More generally a maximal packing of disjoint K_s in Q_T leaves a graph with no K_s and independence at most A=floor(2nΔ/δ²). The elementary Ramsey recursion R(s,A+1)≤binom(s+A−1,s−1) (or any weaker standard binomial bound) bounds the leftover by R(s,A+1)−1. Thus the packed labels within each block are independent in G and have every pair's actual common-neighbor count ≥T. This is a pairwise guarantee, not a common-neighbor guarantee for the entire block.

## 3. Consequence along a hypothetical bounded-gap extremizer sequence

The explicit [progression family](https://github.com/eliottcassidy2000/math/commit/950d4805a2f710988492fc885eb9902655358016) with Behrend 3AP-free sets gives F_1(n)≥n² exp(−C sqrt(log n)) for some constant C and all sufficiently large n (take the progression set on scale floor(n/constant), then pad with isolates). Hence the same lower bound holds for every fixed b. If g stays bounded at cap-b extremizers, section 1 gives δ≫_b Δ≥2m/n. In particular
```
T ≥ n exp(−O_b(sqrt(log n))),   A ≤ exp(O_b(sqrt(log n))).
```
Therefore a high-codegree matching covers n−exp(O_b(sqrt(log n))) vertices: genuinely near-perfect, with every matched missing pair having n^(1−o(1)) common neighbors. Also choose s=floor(c_b sqrt(log n)) for a sufficiently small positive constant c_b. The Ramsey upper bound on the leftover is then at most n^(1/2), for all sufficiently large n, since log binom(s+A−1,s−1) ≤ (s−1)log(s+A). Consequently almost every vertex lies in disjoint s-site groups with all pairs nonedges and huge pairwise codegree. This holds under only the bounded-gap extremal hypothesis, with no assumed degree ratio.

This appears to be the correct high-codegree resource target for further same-order repairs: large independent blocks are not rare exceptions but would cover almost the entire graph. A construction manipulating such blocks must still price private pages and not assume their pair overlaps have a single common intersection.

## Three archive connections

- [March/December disjoint maximal-clique versus Ramsey plateau transfer, Erdős 151](https://github.com/eliottcassidy2000/math/commit/c9b7178f3edfb5788a4fc379cbedf6c0ce62f3c3): a clique guarantee in the *other graph* changes what can be removed while preserving the original resource. Here Ramsey is applied to high-codegree nonedges, not directly to G.
- [Gilbreath first cross-rung neighbor-pair population](https://github.com/eliottcassidy2000/math/commit/d02e3cf6a6a2f3b11cb5901dcc16f859222e063a): the actual intersection count exposes optimizer mass invisible to total degree. Here the pair counting inequality tracks degree into a chosen physical set Y, not the global codegree average.
- [July degree-resolved Hall AMM floor](https://github.com/eliottcassidy2000/math/commit/17a57f0999edb705bf5b4eede7989064c5e6b357): an aggregate constraint is necessary but does not assume a particular degree-resolved transport. Here δ,Δ control the all-set counting inequality; packing huge-codegree cliques gives an explicit remaining structural gate, not automatic availability of a legal edge repair.

Next proof gate: exploit many independent high-codegree blocks while retaining all private pages, or prove another obstruction to their simultaneous arrangement. The original adjacent-cap limit remains open.
