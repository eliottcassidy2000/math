# Exactly when three formal packet switches cancel in the pooled Moore grid

This addresses the [three-switch question](https://app.slack.com/archives/C0CR5PHT4LR/p1797390964206979) in the 90-site equality readout. Let the pooled binary observation of a rectangle switch be
`(n_i+n_j)(m_u+m_v)^T`,
with n and m the two shores' named five-block indicators. For three distinct switches to sum to zero, **one shore must use the same packet pair in all three**. On the other shore precisely two cases are possible:
1. The three packet pairs form a triangle. The switches already sum to zero before pooling.
2. The three pairs are disjoint and their six five-blocks are the six stars of K₆ on its 15 edges. The unpooled switches do not sum to zero; pooling hides a genuine binary difference of formal matrices.

No such nontrivial pooled cancellation exists over the reals: three oriented unit switches whose pooled sum vanishes already sum to zero as packet matrices. This is a classification in the formal switch model, not a claim that a six-star bank or a Moore completion exists.

## Why one pair must remain common

If both pairs of factors of two rank-one matrices are linearly independent, then their sum has rank two: use input vectors isolating the two right factors. Hence the sum of two nonzero rank-one switches can have rank one only when they share a left or a right factor up to a scalar; the third matrix then shares that same factor. Over F₂ the scalar is one. The pair differences of distinct five-blocks are distinct: a collision gives a dependence of at most four columns and each column in such a family has an anchor not contained in the others. Over the reals pair differences are likewise distinct up to sign and never proportional unless they come from the same unordered pair (their entries are 0,1,−1). Thus all three switches use one exact common unordered packet pair.

## Where a remaining three-pair cancellation can hide

Over F₂ the other shore now supplies three pair differences summing to zero. Replace each pair by an edge on packet labels. Its combined incidence is supported on the odd-degree vertices of these three edges. If there are none, the distinct pairs form a triangle. Otherwise a binary dependence of at most six five-blocks remains. Five or fewer are independent by the private-anchor argument, so all six labels must be distinct and the three edges disjoint.

In a dependence of six blocks, each point of any chosen block must lie also on one of the other five. They intersect that block at most once each, so each of the five intersections exists and the positions are distinct. Consequently the six blocks pairwise meet and no label is used three times. This is exactly the star system of K₆. The converse is immediate: each of its 15 labels occurs in two blocks.

Over the reals every nonzero dependence has at least five columns of each coefficient sign: the five points in any selected positive block must be covered by distinct negative blocks, and conversely. At most six columns cannot give a real dependence. The residual linear combination of packet-pair vectors must therefore already vanish before pooling. With three unit switches that just requires the consistently oriented triangle on the varying shore.

## Small fixed read for overlap on both shores

There is also a cheaper special case of the [two-moment locator](https://github.com/eliottcassidy2000/math/blob/8641385ac1d785280650a9ac0b9c0decc93b0e13/research/ramanujan_moore57_universal_pooled_switch_sketch.md). If two switches' pairs intersect on both shores, use only **two 10-bit field symbols**, the pooled bilinear reads giving xy and x²y with the [original injective packet labels](https://github.com/eliottcassidy2000/math/blob/7d136a457e37171cd59b64bd8acee23fb88df371/research/moore57-support90-universal-fixed-switch-sketch.md). Cancellation implies both differences x and y coincide, since xy≠0. A shared endpoint and an injective label map turn each difference equality into equality of the full pair. This scope does not require the stronger all-pair-differences hash or cubic packet features.
