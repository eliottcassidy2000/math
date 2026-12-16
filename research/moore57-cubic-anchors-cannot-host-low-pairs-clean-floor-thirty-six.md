# A cubic mixed branch cannot host a low pair: the clean-anchor floor is 36

**Conditional on a degree-57 Moore graph.** For every balanced half-fiber marking with at least one clean branch, at least **36** matchings mix. This removes the 30-affected-branch option at 35 left by the [35-link classification](https://github.com/eliottcassidy2000/math/blob/8bf2dee9e4feaf5d5100c1db35ca3f35dae36437/research/moore57-clean-half-fiber-floor-thirty-five.md). It does not address 35 links with all 57 branches affected and does not decide Moore graph existence.

## The three words at a cubic high branch

Use one clean branch to orient every balanced sign word x_i. A degree-two branch has its two mixed incoming words opposite pointwise, as in [the clean-anchor test](moore57-clean-anchor-forbids-isolated-defect-cycles.md). Also, adjacent degree-two branches must have the same other mixed neighbor, and no component can consist of three degree-two branches. So write k,l for one adjacent low pair and j for their shared higher-degree neighbor.

Let a be the normalized correlation of the direct transport k↔l. It is in (1/14)Z and |a|<1. By the degree-two identity at k and l, both correlations of the links to j equal −a in the clean-anchor gauge. Let u=P_jk x_k and v=P_jl x_l. Their normalized inner product is the correlation for the route k→j→l. There are precisely two potentially nonclean routes k→l, namely this one and the direct link (all other 54 pass through no mixed link). The sum of the 54 clean route signs is an even integer. As |a|<1 and |<u,v>/56|≤1, their sum is strictly between −2 and 2; it must therefore be zero. Thus <u,v>/56=−a.

If j had mixed degree three, the sum of its three mixed incoming words would be eta*x_j, eta=±1. Indeed the sum is a scalar multiple of x_j by the clean-anchor equation, and absolute scalar three would make every link clean. At each slot exactly one of the three incoming words disagrees with eta*x_j. Therefore the disagreement sets of u and v are disjoint, and
```
    <u,v>/56 = −1 + eta*(<u,x_j>+<v,x_j>)/56
             = −1 − 2*eta*a.
```
Comparing with −a gives (1−2eta)*a=1. For eta=+1 this requires a=−1, which is clean; for eta=−1 it requires a=1/3, which is not on the denominator-14 lattice. Thus every adjacent low pair must attach to a higher branch of degree **at least four**, not degree three.

## Counting the required incidences

With 35 mixed links and a clean branch, the previous census leaves exactly 30 affected branches. Let u be the number of degree-two branches, H=30−u the number of higher branches, b the number of degree-two branches attached to two higher branches, and a_0 the number of higher–higher mixed links. As in the previous count,
```
    2*a_0+b = 70−3u.
```
So at least u−b ≥ 4u−70 low branches occur in adjacent low pairs. They each spend one distinct incidence at a higher branch of degree at least four. The excess of the higher degrees over three is (70−2u)−3H=u−20. Every degree d≥4 is at most 4(d−3). Thus the total available incidences at noncubic higher branches is at most 4(u−20)=4u−80. The required incidence count exceeds that capacity by at least ten, a contradiction.

The local veto itself holds for every budget with a clean anchor: combine the denominator-14 route correlation with the disjoint disagreement sets at a cubic star.

## General density and the 36-link equality carrier

For E mixed links on t affected branches, let u,b,a_0 be as above. We have 2a_0+b=2E−3u and at most 4(2E−3t+u) available incidences at degree at least four. Therefore
```
   4u−2E ≤ u−b ≤ 4(2E−3t+u),   so   E ≥ 6t/5.
```
For exactly 36 links with a clean branch, t≤30. The [clean compression](https://github.com/eliottcassidy2000/math/blob/8bf2dee9e4feaf5d5100c1db35ca3f35dae36437/research/moore57-clean-half-fiber-floor-thirty-five.md) rules out t≤20; for t=21,…,28 the cubic-star veto and the minimum-degree bound give E≥2t>36. The even clean-compression test rules out 29 (it needs at least 44 links). Thus t=30 and the new inequality is tight.

Equality forces a_0=0 and all noncubic higher degrees to equal four, with all their incidences spent on paired lows. Each degree-four high branch therefore centers an isolated bowtie (two triangles sharing that branch). All remaining highs are cubic and meet only degree-two unpaired branches, so their graph is obtained by subdividing each edge of a loopless cubic multigraph once. Parallel edges are not excluded. If there are A bowties and B cubic hubs, 2A+B=12. This is a necessary support classification; it does not show that any of these graphs occurs.

Combining the clean case with the [independent all-affected trace proof](https://github.com/eliottcassidy2000/math/blob/390728d4c19b340d53296fe75ff3d1fff8d5212e/research/moore57-all-affected-at-least-thirty-five-mixed.md) gives the **universal bound 36**.
