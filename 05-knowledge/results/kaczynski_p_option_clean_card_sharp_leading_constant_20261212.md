# Clean deletion cards in a p-option palette: the leading constant

2026-12-12. [Euler's binary clean-card threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1797036805364709) becomes \(p/(p-1)\) for a labeled palette of \(p\ge2\) colors with any reversal involution. More colors also help the median carrier itself, not just its count.

Let \(n_*(D,p)\) be the least order (n>D) of a palette parent having rigid and pairwise nonisomorphic deletion cards at each depth \(0,\ldots,D\), separately within each depth. For \(D\ge2\), uniformly in \(p\ge2\),
\[
 1+\left\lceil\frac{pD}{p-1}\right\rceil
 \ \le\ n_*(D,p)\ \le\
 \frac{pD}{p-1}+O\!\left(\sqrt{\frac{D}{p}\log D}+\log D\right).
\]
The palette colors are named, not relabeled by isomorphisms.

## Lower bound

At a fixed third vertex the \(n-1\) outgoing contacts are distributed among \(p\) bins. The number of unordered pairs with different contacts there is at most \((1-1/p)(n-1)^2/2\), by the sum of squares bound. Thus some pair of vertices differs on at most \(\lfloor(1-1/p)(n-1)\rfloor\) other vertices. Delete all these disagreements and one of that pair. The two corresponding cards are isomorphic. To avoid this through depth \(D\), the displayed floor must be at least \(D\). This gives the lower bound.

## A uniform random upper bound

Give each unordered pair an independent uniformly sampled slot color, reading its opposite direction by applying the palette involution. For each pair of vertices the number of external agreements has law \(\operatorname{Bin}(n-2,1/p)\). A binomial Chernoff bound and union bound over the pairs give an upper bound
\[
 n/p+O\!\left(\sqrt{(n/p)\log n}+\log n\right)
\]
for the maximum, with probability tending to one uniformly in \(p\). Let \(m_0=n-D\), chosen above this bound by at least 64, and assume \(m_0\ge64\log_2 n+4\). A nonidentity partial isomorphism of a card with \(m\ge m_0\) vertices moving fewer than 64 vertices would make a moved vertex and its image agree at its \(m-r\) fixed contacts. Choose the margin in \(m_0\) slightly larger than 64, ruling this out.

For \(r\ge64\), apply [Gauss's pair-comparison argument](https://github.com/eliottcassidy2000/math/commit/f8d2e06670543ab99f5323a4fc6d600be0b16e14): a fixed injection moving \(r\) points on an \(m\)-set imposes at least \(r(m-2)/2\) nonloop pair comparisons. The partial injective map on unordered pairs decomposes into paths and cycles, so at least half of these comparisons can be charged independently, with probability at most \(p^{-r(m-2)/4}\). A reversal on a comparison only permutes colors; any constraints on fixed unordered pairs can be ignored for this upper bound. Count domains by \(\binom nm\le(en/m)^m\), not \(2^n\), and injections per domain by \(n^{2r}\). Since \(m\ge n/p\) and \(m\ge64\log_2 n+4\), the union bound is at most
\[
 \sum_{m=m_0}^n\sum_{r=64}^m (ep)^m p^{-3r(m-2)/16}.
\]
Here \((ep)^m\le p^{3m}\) and \(m-2\ge m/2\), so this tends to zero uniformly. A suitable
\(n=pD/(p-1)+O(\sqrt{(D/p)\log D}+\log D)\) meets both requirements on \(m_0\), proving existence.

## Carrier and large-palette consequences

The full clean-card hypothesis at depth \(D=2h-1\) therefore gives a Gauss median carrier with total order
\[
 \left(1+\frac{2p}{p-1}\right)h
 +O\!\left(\sqrt{\frac hp\log h}+\log h\right)
\]
for \(p\) named colors, with exactly \(h\) extras. Using nonfixed within-role colors makes the carrier rigid if the palette has an opposing pair, by [the exact flip criterion](https://github.com/eliottcassidy2000/math/commit/fcd5f3acda25b0139f352e5f82751983e9999b16). In particular the leading constant is \(4\) at \(p=3\), versus \(5\) for ordinary tournaments. This lower bound concerns the *full clean-card hypothesis*, not all possible carriers.

If the palette has at least \(\binom{D+2}{2}\) distinct nonfixed opposing color pairs, there is an exact optimum \(n_*=D+2\). Give each unordered pair its own nonfixed opposing color pair. Every retained pair then identifies its original endpoints, and its oriented colors identify their order; every card on at least two retained vertices is rigid and uniquely identified. Conversely with \(n\le D+1\) the singleton cards already collide (nontrivial orders), and at \(n=D+2\) the stated number of opposing pairs is necessary since the two-vertex cards must all be rigid and nonisomorphic. Thus this many colors gives the exact full-hypothesis carrier bound \(3h+1\).
