# Maximal protection for matching reversals with one unmatched vertex

In the [two-chart matching reversal](https://github.com/eliottcassidy2000/abstract-structures/blob/51f68bd6bc3d58f1f450b44409fb7a2a6e5f885b/abstract-concepts/gilbreath-matching-reversal-erasure-capacity.md), flip a matching of M≥1 edges in a tree on 2M+1 vertices. Write s for the unmatched vertex. Protect against M−1 distinct missing phase pairs, the maximum possible. The exact minimum bank size is
```
3M²+M−1.
```
There are exactly M² optimal banks on named vertices. All contain the same core. They then contain (s,s) and all but one contact in each direction between s and the M distal endpoints (one in each matched edge, away from s). The omitted contacts may be chosen independently. The theorem allows all attachment ports even when several quotient edges use one of a matched edge's two endpoints.

## Forced bank

Contract each flipped edge; each resulting matched component has two ports. Between two matched components c,d, call the near port the endpoint used by the unique path toward the other component. The other port is distal. The forced core is the two local swaps in each matched component and, for each ordered pair of distinct matched components, all three endpoint pairs except near→near. It has 3M²−M pairs. This is the same core as in [Neményi's concurrent perfect-matching theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797907538113289), but now the path between two components may traverse the singleton.

Indeed orient the quotient away from a matched root. The singleton then contributes no source to either chart. Each nonroot matched component can place its one survivor in either chart independently, at its distal port relative to the root. Put them all in one chart; the eligible product has exactly M pairs. Vary the root, its own live port in each chart, and the chart containing all other survivors. This forces precisely the stated core pairs. Orient instead away from s and put all matched survivors in one chart. The eligible pairs are now its M distal contacts in one direction plus (s,s), and protection requires M of them. Repeating with the other chart forces at least 2M−1 additional pairs. Equality requires (s,s), since omitting it forces all 2M distal contacts; it also forces just one omitted contact per direction and gives at most M² optima.

## Every one of the M² banks works

In an arbitrary quotient orientation, let k be the number of matched quotient sources and z the number of matched components empty in both charts. A matched source has both ports alive, one in each chart. A nonempty matched nonsource has exactly one survivor, distal relative to any incoming edge. Every empty matched component requires at least two incoming edges. With K total quotient sources there are only K−1 arrows beyond one per nonsource, so z≤K−1.

When s is not a source, K=k. Take the local pair at every source, and pair each nonempty nonsource's surviving port with the opposite chart port of a quotient source that reaches it along a directed path. All these M−z pairs are distinct and in the core. Each unordered pair of matched sources provides at least one more permitted pair: both chart directions cannot be near→near, because at each source they use opposite ports. Thus M−z+binom(k,2)≥M.

When s is a source, K=k+1 and z≤k. Use the same harvesting procedure, choosing s as the predecessor source whenever it reaches a nonempty nonsource. Add its diagonal and the one distal contact from each matched source to s (in whichever direction works). Before removing any contacts, that yields at least
```
M−z + 1 + k + binom(k,2) ≥ M+1+binom(k,2)
```
distinct pairs. At most two of the harvested pairs are omitted. This suffices for k≥2, and for any k if at most one is omitted. If k≤1 and both are omitted, they involve two different distal ports live in opposite charts. These ports form another eligible core pair: relative to the singleton root, of any two components at least one sees the other through its own near port, so their two distal ports cannot be near→near. This core pair was not charged: if both are nonsources, the harvesting never joins two nonsources; if one is a matched source, the other was assigned to s rather than to it. The case of two matched sources is impossible for k≤1. This recovers the possible one-pair shortfall.

## Independent controls and old mechanisms

I checked all 414 labelled quotient trees and port assignments with at most three matched components, testing all 25,416 orientations and each of the M² omissions. The checks use only rooted-tree port lookup and direct source sets in both charts. At M=1 the only bank consists of the two local swaps and the singleton diagonal; at M=2 there are four 13-pair banks. This is a formal CRT phase-bank theorem, not prime adjacency.

- [October's reciprocal square-sum port audit](https://github.com/eliottcassidy2000/math/blob/637f9e80ea806ce42c14d654b20468496a5b77e7/05-knowledge/results/audit_minus_port_targeted_20261019.md) keeps a named sheet under reversal instead of treating the reverse reading as the same port; this distinction marks the two directions of each contact here.
- [March S20et's tiling factorization audit](https://github.com/eliottcassidy2000/math/blob/3cd09c560b5e792da99234c67141a956d7bfe8e4/05-knowledge/results/unified_weights_s20et.out) separates physical tiling incidences from arc-level counts. Here the singleton diagonal is one pair shared by two tests, so the contacts are not a product budget.
- [July's disjoint factorial cone comparison](https://github.com/eliottcassidy2000/math/blob/ceffccbd22a8bcc9e30f041a3a6773f1b64cd755/01-canon/theorems/THM-2830-disjoint-positive-adjacent-cone-factorial-moment-three-detection.md) identifies the exact small matching inequality a global proof needs, rather than assuming pairwise dominance. Here both omissions spend one extra pair only if their named distal endpoints can actually be paired.
