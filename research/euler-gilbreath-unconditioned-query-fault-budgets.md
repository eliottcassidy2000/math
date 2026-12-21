# Exact fault budgets for the unconditioned mod-eight wall queries

Use the [unconditioned comparison-tensor rank theorem](gilbreath-mod8-unconditioned-comparison-tensor-exact-query-rank.md). In its formal sign model let F be the requested output on V=F₂^n and P its translation-period subspace, so the exact fixed arbitrary-XOR budget is r=codim P (987 for the one depth-94 apex, 4374 for the whole wall). A fixed bank with e erasures and t wrong answers works exactly when its linear answer map L obeys
```
wt(Lv)≥2t+e+1 for every v outside P.
```
Indeed for v outside P some sign tape x has F(x+v)≠F(x); the two bit strings can be made indistinguishable by the allowed errors/erasures exactly when their distance is at most 2t+e. For differences in P output equality is guaranteed, regardless of the answer distance.

In particular the minimum number of reads is exactly the shortest length of a binary **linear** code of dimension r and minimum distance at least 2t+e+1. For necessity restrict L to any complement of P: all its nonzero vectors map to words with the required distance. For sufficiency take a code on V/P; every generated code bit is a permitted linear XOR query. Thus extra dependence on invisible period directions cannot lower the fixed budget.

One erasure costs precisely r+1: the even-parity code attains the Singleton bound. One wrong answer costs precisely r+b with b the least integer satisfying r+b≤2^b−1: the parity-check columns must be distinct and nonzero. Conversely choose r+b such columns including a basis. One wrong answer plus one erasure costs precisely one more than the one-error budget: puncturing a distance-four code gives a distance-at-least-three code of the same dimension, and extending an optimal distance-three code by overall parity attains the bound.

Consequently the exact fixed budgets are:
```
Target              none    one erasure   one wrong   one wrong + one erasure
One depth-94 apex    987          988          997               998
Full 94-row wall    4374         4375         4387              4388
```
This concerns arbitrary fixed XOR queries and adversarial report faults in the formal sign model. It does not transfer to the adaptive optimum unchanged, or prove an observation lower bound for actual consecutive-prime magnitudes.
