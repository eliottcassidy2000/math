# Two half-address charts recover the whole overlap, and K4 supplies the spare

This extends [the all-chart overlap](https://github.com/eliottcassidy2000/math/blob/2bbe596cc5144390473b5a668b95705dc3e6067c/research/euler-k4-three-midpoint-charts-one-seam.md) and the [half/parity dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/535467695c256eada77f3c829d6dceaf88679287/concepts/information/half-address-parity-legs-and-mixed-arity-smith-budget.md). The Pythagorean identity is the energy split into sums and contrasts; the integral lifting law depends instead on the arrangement of named overlaps.

## Exact criterion

Fix N=b^h labelled leaves, b≥2, h≥1. A chart stores the total sum and at every vertex the differences of equal-size child sums against one of the children. For a nonempty bank of charts form a graph on leaves, joining any siblings at the bottom of any chart.

The bank gives the same integrality criterion as *all* balanced charts iff this graph is connected. If connected, every difference of leaf values is integral, by composing differences along paths. The common root sum then forces the common fractional part to lie in (1/N)Z. Conversely this fractional part cancels in each contrast of any chart. If disconnected, pick a prime p|b and put 1/p on one component and zero elsewhere. Each bottom block is monochromatic and has integral sum, so every chart register is integral but the fractions differ. More generally, the p-torsion of the bank's allowed fractions is precisely a copy of F_p per connected component: at order p, the bottom equalities are necessary and make higher reads automatic. After anchoring one leaf, its rank is the number of components minus one.

For h≥2 two charts are optimal. For existence write the leaves cyclically and choose the partitions into consecutive blocks of size b, starting at indices 0 and 1. Every successive pair is together in at least one partition. Above the bottom, either chart can be grouped however desired. The connected bank still misses a *single cyclic register* Z/N, not h independent bits: read the anchored residue N·x_i modulo N after establishing the pair differences. At h=1 one chart already compares the whole leaf set.

## Binary: three charts are optimal against one whole-chart erasure

On four leaves take the three perfect matchings of K4. Any two colors form a spanning cycle. On any such three-edge-colored cubic graph replace one vertex by a triangle; name its vertices by the colors 1,2,3 of their external edges. The internal edge between i and j gets the third color. Each color remains a perfect matching. The spanning cycle on colors i,j replaces its old visit to the vertex by the two-edge path through the third vertex. Thus any two colors still form a spanning cycle. Each expansion adds two vertices, so this works for every even size ≥4, including all binary depths ≥2. Complete the upper levels arbitrarily. With three charts, any two survivors certify the full overlap. Two charts cannot protect against losing one, since one chart alone is disconnected at these depths.

The triangle used in the expansion is the local three-way choice. The K4 matching dictionary supplies three *distinct* views; the construction preserves pairwise spanning, a stronger guarantee than simply retaining an aggregate norm.

For comparison, with two independent uniform perfect matchings on 2m leaves, m≥2, exactly 2^(m−1)(m−1)! choices of the second give a single alternating cycle for a fixed first. Count cyclic orders on contracted first-matching pairs and insert the two endpoints in each pair, dividing by reversal (or count the two alternatives directly for m=2). Thus the success probability is 4^m/[2m binom(2m,m)], asymptotic to sqrt(pi)/(2 sqrt(m)). The offset design removes that random loss.

These are exact finite chart statements. They do not assume a Moore graph or give an arithmetic height bound.
