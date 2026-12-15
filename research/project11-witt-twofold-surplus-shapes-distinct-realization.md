# Surplus shapes in sharp twofold Witt line obstructions

Cauchy [classified the binary necessary shapes](https://github.com/eliottcassidy2000/math/blob/8b929395c5319471ca6bb7033583bb22bd393214/research/project11-witt-line-cover-excess-rigidity-at-first-two-loads.md). They are all realized at the first twofold load by genuine distinct punctures in every odd binary dimension at least five. The first dimension and the near-full load admit only the affine-plane shape. Over larger fields the same divisible-length constraint gives a different rigidity and an obstruction to distinctness in the projective plane.

As in the [exact multiset budget](https://github.com/eliottcassidy2000/math/blob/25ba377b1395ffc05f8821e2acda086e2afd68e5/research/project11-witt-line-obstructions-arbitrary-deletions.md), use the full effective mark dimension n, with n−1 shared marks and whole-puncture deletions, and interpret a line by its genuine codimension-two puncture in one rank-one trace chart. A sharp odd-dimensional line cover at load λ≡2 mod (q+1) has a q-divisible excess multiset of length 2q.

## The larger-field shape theorem

If q≥3, every q-divisible projective multiset of length 2q has shape 2q at a point, or q each at two different points. Indeed for a point p of positive weight w every hyperplane through it has weight at least q. The mean weight of such a hyperplane is
    w + (2q−w)[n−2]_q/[n−1]_q < w + (2q−w)/q
unless all the weight is at p (then there is nothing to prove). If w≤q−2 the upper bound is at most q−1+2/q<q. Thus every support point has weight ≥q−1. For q≥4 there are at most two; for q=3 the only extra possible support size is three, all with weight two. A hyperplane can isolate one of three distinct points over F₃ (among the hyperplanes through that point, those through either other point form a proper union), contradicting divisibility. When there are two points, a hyperplane separates them and forces each weight to be a multiple of q.

In particular, for q≥3 and n=3, the exact multiset cost at λ=2 **cannot** be attained by distinct lines: both shapes need some point of degree at least q+2, but only q+1 different lines pass through any point of PG(2,q). This is a distinctness gap, not a claimed exact minimum above it. The mass criterion is the first case of [Kiermaier–Kurz](https://arxiv.org/abs/1707.00650); the short averaging proof here additionally fixes the support at mass 2q.

## Binary distinct realization at λ=2

Work in F₂^5 with vectors represented by the integers 0,…,31 in bit coordinates. There is an eleven-line ordinary cover C with triple point 1. Its eight other lines are the graph cover outside the last three coordinate directions (use multiplication in F₂[t]/(t³+t+1) with the first two coordinates embedded), with coordinate bits 0 and 2 swapped. The three lines inside the transformed three-space are (1,8,9), (1,16,17), (1,24,25).

The following two invertible maps, specified by the images of the ordered standard basis, give covers disjoint from C:
    [1,24,29,21,30]  and  [2,24,29,21,30].
These are verified in the replay as line sets, not just by point counts. C union the first image has excess 4 at 1. C union the second has excess 2 at 1 and 2 at 2. For the four-single-point shape start in F₂³ with the six lines other than (1,2,3); the four points of its affine complement have degree three.

To increase dimension by two, embed that cover in Y, decompose the new space as X⊕Y with dim X=2, and use two distinct cosets of the multiplication graph family in Hom(X,Y). Each coset covers outside Y precisely once, and their graph lines are disjoint from those in Y and from each other. This amplifies both total line count and dimension, preserving the exact excess shape. Thus every odd n≥5 realizes every allowed binary shape using distinct lines. In dimension three the valence bound forbids excess above one at load two. More generally at the distinct binary load λ=R−1, where R is the number of ambient lines through a point, the same valence bound allows only the four-single-point affine plane. It is attained by the [complementary partial spread construction](https://github.com/eliottcassidy2000/math/blob/25ba377b1395ffc05f8821e2acda086e2afd68e5/research/project11-witt-line-obstructions-arbitrary-deletions.md).

## Distinct realization over larger fields

For odd n≥5 put M=[n]_q, R=[n−1]_q=(M−1)/q, K=(M+q)/(q+1), and L=MR/(q+1). An optimum ordinary cover has K lines and one core of multiplicity q+1. Distinct-core realizations at λ=2 exist for every q: randomly apply an invertible relabeling to one copy. The expected common line count is K²/L and the chance of coincident cores is 1/M. Their sum is below one: clearing denominators gives M²−(2q²+2q+2)M−q³+q+1>0 for M≥[5]_q. Thus one relabeling has neither defect.

For odd n≥7 one can also fix the core and choose disjoint copies. Relabel uniformly in its stabilizer, which is transitive on the lines through that point and on the lines missing it. The expected overlap is
    (q+1)²/R + (K−q−1)²/(L−R)
    < ((q+1)² + M/(q+1))/R < 1.
For the last inequality use M>q(q+1)³+q+1, valid in dimensions at least seven. This yields the 2q-at-one-point shape. The binary n=5 seed above covers the small binary case without an expectation argument. No same-core assertion for general q≥3 in dimension five is needed here.

## Separate archive checks

- [Level-11 signed frieze transport](https://github.com/eliottcassidy2000/math/blob/033e1df3ea2e2488998b602afd625df4d42d25e6/05-knowledge/results/level11_simplex56_frieze_jacobian_20261206/README.md): explicitly transport a marked configuration through a change of coordinates; the seed lists both lifts, not merely an orbit size.
- [Aliquot 220/820 double-null](https://github.com/eliottcassidy2000/math/blob/89f6b37886b1b3e7e0cc8f14c5c7a4a9bcd93555/05-knowledge/results/aliquot_220_820_double_null_log_zeta_20261209.md): simultaneous zero relations are stronger than one scalar cancellation. Here all hyperplane counts, rather than one total, determine the larger-field excess shape.
- [Golay centroid repair under rebracketing](https://github.com/eliottcassidy2000/math/blob/518af4cbf29eaf2064a507aab1476e2b3bfbb07a/05-knowledge/results/kaczynski_golay_pair_bracketing_exact_centroid_repair_budget_20261212.md): a repair count can be tied to named local states. Here different minimal covers likewise give different addresses with spare deletion tolerance.

Fixed comparison and whole-puncture faults only; the proof neither lifts a line across primes nor sets a global height.
