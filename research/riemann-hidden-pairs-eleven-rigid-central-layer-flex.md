# Eleven sites are rigid; the central layer later supports invisible trades

The [eleven-site dual certificate](https://github.com/eliottcassidy2000/math/blob/89b30a81e2351f9f02a585acd0776d1b57b2e411/research/hardy-two-hidden-pairs-dual-drops-third-type-at-26.md) has all three comparison types binding and positive dual mass; size four, singletons and the trivial cut are excluded. The [through-six pinning](https://github.com/eliottcassidy2000/math/blob/a6fcdb3e6c09eaccb725b88cb50257ee63b486d8/research/two-hidden-pairs-ten-sites-excluded-layer-fourier-proof.md) works unchanged at eleven: its labeled equations only require at most six distinct sites, and its disjoint-edge equality argument works. The [omitted-cubic criterion](riemann-hidden-pairs-forbidden-slice-polynomial-criterion.md) therefore applies: the symmetric bank is the only optimum at eleven, without a numerical rank check.

Its per-cut weights at sizes 2,3,5 are respectively 2,11,7 divided by 5159. Indeed the dual note gives total mass numerators 10,165,294 divided by 469, distributed over 55,165,462 cuts. Since a multiset's count at a size-2 cut must be 2/5159 of its total length, the least exact-attainment length is **5159**, realized by duplicating each cut according to its numerator.

## Explicit nonrigidity at 23–27 sites

Write x_i for a bit indicating membership in a cut. Each comparison between two possible hidden matchings depends on at most eight named bits. A signed mass perturbation orthogonal to *every* function on up to eight named bits consequently preserves the distance of every individual pair of hypotheses. It also preserves total mass.

For 23 sites, pair 22 sites arbitrarily and leave the last alone. The function

    u(x) = (-1)^(sum x_i) product_{11 pairs ij} (x_i - x_j)

is a nonzero, well-defined function on unoriented cuts: both factors change sign under complement. It is supported on sizes 11 and 12, the same central layer modulo complement. Given any eight or fewer named sites, there is a pair disjoint from them. Its swap leaves their reported bits unchanged, preserves support and parity, and reverses the sign of u. This proves the required orthogonality, with no use of the stronger Fourier pinning. Now add or subtract a sufficiently small multiple of u to the uniform optimal bank. It remains nonnegative because its entire support lies on a positive-mass layer. Hence there are distinct optimal labeled banks at 23, with exactly the same distance on *every* labeled comparison, not only the three binding types.

The same construction applies to all the listed sizes:

| n | Number of paired sites | Force the remaining bits to have weight | Sign correction beyond the pair product |
|---|---:|---:|---|
| 23 | 22 | unrestricted | full parity |
| 24 | 24 | 0 | none |
| 25 | 24 | unrestricted | none |
| 26 | 24 | 1 among the two remaining bits | none |
| 27 | 26 | unrestricted | full parity |

Take a product of oriented pair differences, and multiply by the indicated weight constraint and sign correction. Each row is complement-even and supported on a positive central layer of the certified uniform bank. At least eleven disjoint swaps are available, so this actually annihilates all marginals depending on ten or fewer labels. Given rational optimal weights the perturbation can be rational, so these are also distinct finite optimal multisets after clearing denominators. This is a separate phenomenon from the forced zero mass of size nine at 24: the symmetry-average profile is unique while the labeled bank is not.

The bridge to the [hidden factor-pair experiments](riemann-polynomial-projection-hidden-matching-and-marked-wraps.md) is the precise distinction between retaining named comparison values and reconstructing the global object. Here even the full vector of labeled comparisons cannot recover the bank because their local supports cannot see an alternating central-layer trade.

## The trade itself punctures across the plateau

For the 24-site product, forget one coordinate y whose matched partner is x. Pushforward on signed masses sums the values at y=0 and y=1; the local factor x−y becomes 2x−1. Every other pair remains mixed on the support. Their 22 bits contribute eleven ones, so the full 23-site parity character is (−1)^(11+x)=2x−1. Thus the 24-site invisible trade punctures to exactly the displayed 23-site invisible trade, up to the sign from pair orientation. This strengthens the [symmetric puncturing plateau](https://github.com/eliottcassidy2000/math/blob/058c228e68cccaa55574505b2438ba22b9e3dd1a/research/lagrange-hidden-two-pairs-23-24-puncturing-plateau.md): the plateau transports a concrete nonconstant invisible direction, not just the uniform mass profile. Using complement classes instead of the oriented cube gives the same pushforward, since each class has two representatives at both sizes.

## Nonrigidity for every n at least 19

For an unbalanced positive layer of smaller size k≥9, choose nine disjoint pairs. Write s for the number of selected sites in the remaining set R. Multiply the product of nine oriented differences by

    1[s=k−9] − 1[s=(n−k)−9].

The factor is complement-odd, so the trade is complement-even. It has nonzero support in that single cut layer, and nine pairs make it invisible to eight-site functions. If the layer is balanced and k≥10, use ten pairs, whose product is complement-even, and impose that exactly half the residual sites lie in the cut. These constructions prove nonuniqueness whenever the symmetric optimum has a positive layer with either property.

The [finite exact certificates](https://github.com/eliottcassidy2000/math/blob/1c2c8c6d1c883481555b66c1c14cd6145368a95e/research/erdos-two-hidden-pair-banks-size-11-through-40.md) give such a layer for every n from 19 through 30. Beyond that a one-comparison bound suffices to force one. Compare two different perfect pairings of four named sites. A size-k cut can distinguish them on just four specified 2–2 traces on those sites. Each trace has probability at most k(k−1)/(n(n−1)) under the symmetric k-layer, by ignoring the two required exclusions. Thus a symmetric bank supported entirely on k≤8 has minimum separation at most 224/(n(n−1))<1/4 for n≥31. Independent fair cut bits already give at least 1/4: one matching is uncut with probability 1/4 and the union of two distinct matchings has at least three independent equality constraints, so both are uncut with probability at most 1/8. A symmetric optimum must therefore use a size k≥9. If it is balanced then n≥31 ensures k≥10. This proves labeled nonuniqueness for **every n≥19** without needing to know the winning cut sizes beyond the finite certificate range. It makes no claim about n=13 through 18.
