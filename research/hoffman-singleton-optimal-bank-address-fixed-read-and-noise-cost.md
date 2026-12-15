# Identifying a marked optimal bank costs 49 fixed sites, even though its core has a 126-line quotient

The question here is **which optimal Hoffman–Singleton observation bank was chosen**, not how many hidden guard colors must be read to certify balance. The unknown object is one of the [6,300 marked 26-site remainders](https://github.com/eliottcassidy2000/math/blob/4b14497b230da9eb890eeac580f4b491b91c7e0b/research/hoffman-singleton-observation-banks-swap-gap-and-equiangular-cores.md), and a read returns membership of one named vertex. The exact fixed-bank identification cost is **49** clean reads. If as many as t specified read outputs can be adversarially altered (repeated reads allowed), the exact fixed cost is **50(t+1)−1**; for one error this is **99**. These are marked-bank address costs, not the 24-observation repair cost.

## Every named pair can be the entire discrepancy

Each pentagon core U extends to an optimal bank U∪{v} for every v outside it. Given any two vertices p,q, some core omits both. Indeed the Hoffman–Singleton automorphism group has the two pair orbits adjacency and nonadjacency: use vertex transitivity and its [S₇ neighbor action](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1r77/pdf/#page=27), which also acts transitively on the six leaves in each branch (equivalently use the rank-three action). A fixed complementary shore contains both an adjacent and a nonadjacent pair, so transport it to a shore containing p,q and take the other shore as U. Thus U∪{p} and U∪{q} differ at precisely these two sites. Even on the well-separated 126-line quotient, the physical hub fiber supplies discrepancies on *every* named pair of the original vertex set.

It follows that omitting any two sites from a fixed membership probe bank leaves some collision. Forty-nine sites suffice because all banks have the same size, so the remaining membership bit is inferred.

## One repeated read budget, sharp for every t

Write m_i for the number of times the fixed probe bank reads site i. A clean report is a binary codeword with repeated coordinates. Distinct banks remain identifiable after t wrong outputs iff all such codeword distances are at least 2t+1. By the discrepancy construction a necessary condition is
```
m_i + m_j ≥ 2t+1   for every distinct named pair i,j.
```
It is sufficient too, since any two equally sized but different banks differ at at least two sites. If the smallest multiplicity h is at least t+1 the total is at least 50(t+1). If h≤t every other multiplicity is at least 2t+1−h, giving a total at least h+49(2t+1−h), minimized at h=t. Thus take multiplicity t at one site and t+1 at the other 49, which attains the claimed optimum. In particular one wrong output cannot be corrected by reading every site just once. This lower bound concerns fixed *single-site* queries; it is not a lower bound on an arbitrary weighted linear read or an adaptive strategy.

This is the same kind of distinction as the [Ferrers carry sidecar](https://github.com/eliottcassidy2000/math/blob/8854717873e7020ff82e7be09f114ca0ab2304f1/research/ferrers-width-fibers-optimal-five-symbol-fixed-sidecar.md): an efficient quotient or short address does not automatically supply an efficient physical observation protocol. In the guard itself, deciding whether to stop after actual color observations is an independent [certificate problem](https://github.com/eliottcassidy2000/math/blob/5de3d5066cad6c30d8363a32945e4357494cf20e/research/petersen-ferrers-optimally-adaptive-pin-cost.md).
