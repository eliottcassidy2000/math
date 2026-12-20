# The intermediate mixed-triangle lower bound is sharp on sufficiently wide prime shores

Let k roots, m≥k leaves, and 2≤d≤k. For prime m satisfying
```
floor((m−1)(d−1) / [2(k−1)]) ≥ ceil(d/2),
```
the exact minimum size of a distinct mixed-triangle bank of switching-class distance d is
```
d[binom(m,2)+binom(k,2)].
```
So the remaining intermediate-distance question has an exact solution on this infinite family. For d=2 it suffices to have prime m≥2k−1. The construction uses only mixed triangles, so it inherits the [quaternionic volume separation](https://github.com/eliottcassidy2000/math/blob/1f1e967d34bc9cda4c13385306d003fadeb3186e/research/bsd-quaternion-multiroot-trimmed-bank-optimal-gap.md); it makes no arithmetic point-extraction claim.

## Spend the anchor reads across all roots

The lower bound from [the full-distance bank](https://github.com/eliottcassidy2000/math/blob/f1990a958bc50e6d7fdc976036c6569f93db3e63/research/euler-bsd-quaternion-distance-k-minimum-mixed-bank.md) applies: flip one same-shore edge to force at least d reads on that edge, and every mixed triangle counts on exactly one same-shore edge. The [intermediate Harary repair](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md) adds reads to a crossed anchor bank. Instead redistribute the existing leaf-pair reads to wire the nonanchor roots directly.

Name one root a. Each leaf pair is read with a and with d−1 other roots. For each nonanchor root b, let G_b be the graph of leaf pairs read with b. Arrange that every G_b is d-edge-connected. Independently, read every root pair at the same d named leaves. These two families give exactly the stated count.

To build G_b, identify the prime number m of leaves with Z/mZ. Circular steps ±s, s=1,...,(m−1)/2, partition the complete graph into edge-disjoint Hamilton cycles: a nonzero step runs through the whole field. Assign each cycle to d−1 distinct nonanchor roots, by running around a cyclic roster of k−1 names and dealing successive blocks of size d−1. Each root gets at least floor((m−1)(d−1)/(2(k−1))) cycles. Every cut crosses each assigned cycle at least twice, so each G_b has edge connectivity at least d.

## Distance argument with no reliability assumption on the a-star reports

Work over F₂ and gauge all edge differences incident to a to zero. Write w_ij for a leaf-edge difference and u_b(i) for a root-to-leaf difference at nonanchor b. Across an edge ij of G_b, the XOR of the measured triangles aij and bij is u_b(i)+u_b(j); the possibly nonzero w_ij cancels. For a fixed b these pairs of measured reports are disjoint as ij varies. If u_b is nonconstant, its cut in G_b has at least d edges and each needs at least one nonzero measured difference. Thus any codeword of weight <d has every u_b constant.

When all these functions are constant, each leaf edge w_ij gives d identical measured differences (including aij); each measured root pair likewise gives d identical differences because its two root-to-leaf terms are now independent of the leaf. Therefore a nonzero word cannot have weight <d. Moreover a zero word is precisely a switch: in the a-gauge it has w=0, u_b=0 from the measured pair a,b, and then every root edge zero. A single leaf-edge flip attains weight d.

One can also decode under 2t+f<d using d disjoint paths in each G_b to recover the relative u_b differences from the two-report contrasts. After that, the d copies of each leaf pair or root pair align by known corrections and can be decoded by majority. In particular the construction uses arbitrary erroneous reports, not just erasures of whole roots.
