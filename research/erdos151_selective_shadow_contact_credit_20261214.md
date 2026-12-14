# Charge the isolated shadow's lost contacts, not just its size

This extends [Littlewood's selective-shadow cut](https://github.com/eliottcassidy2000/math/blob/e678e9a89f1e6951f186996566d2c8e3b1e0bcf0/research/erdos151_selective_shadow_cut_20261214.md) and [Euclid's all-contact shadow bound](https://github.com/eliottcassidy2000/math/blob/6267fa76167fdc44c29fe34e271d4cc95c8b48e5/research/erdos151_touched_center_all_contact_shadow_20261214.md). A shadow vertex of a retained isolate costs an outsider, but its removal also takes away contacts that the active parents cannot spend. The two charges must use the same selected shadow.

For example, at maximum degree nine and order at least 40, if a degree-nine center has exactly one free neighbor and that neighbor has exactly one exterior neighbor, **three contacts from that exterior vertex to the eight active parents suffice** for a safe ten-set, with no restriction on the other marks. With three free neighbors, retain two: their combined shadow can have size five, rather than three, if it accounts for at least five contacts to the active parents. Neither example settles the general marked case.

## The contact-credit test

Use Littlewood's notation I,J,j,r,m,M,u,ε,Q for the isolates, retained isolates, active-parent count, usable outsiders, parity and nominal contact supply. Write T=S−I for the nonisolated core, Z=N(J) outside N[v] for the discarded shadow, and h=2u−Q. We have Q=M(d−2)+(r−j)−ε. Let
```
ℓ = 2(e(T)−ceil(m/2)) + Σ_{a∈S−J}(d−deg(a)) + e(S−J,Z).
```
The available contact supply is exactly Q−ℓ: the first term is the link's parity-adjusted overrun, the second is the true degree deficit, and the third charges the discarded outsider contacts. Each is nonnegative and may independently be replaced by a lower bound.

Under failure w≥max(0,h+ℓ), and the number of exact-two-contact outsiders is at least 3u−Q+ℓ−2w. If x=M−w, the nonsimple side has at most q=(d−2)x+min(x,r−j) contacts and at most wx distinct mixed pairs. Hence the count of simple supports is at least
```
F ≥ 3u−Q+ℓ−2w−min(q, floor((q+wx)/2)).
```
Compare with any valid edge ceiling for triangle-free K₂,₃-free graphs on w sites, for every w between max(0,h+ℓ) and min(M,u). This uses the all-contact wedge even if representative edges are not free; the retained isolates are independent of all inserted outsiders. The exact small ceilings are [0,0,1,2,4,5,7,9,12,14](https://github.com/eliottcassidy2000/math/blob/28b23cb6d5426edfa5b1ea06eab275eb6fdd9606/research/erdos151_touched_center_shadow_exact_support_ceiling_20261214.md).

The two examples are integer certificates. For d=9,n=40, r=j=1, B=1, ℓ=3, the possible w range is 5 through 8, and the successive F lower bounds are 6,8,11,16. For r=3,j=2,B=5,ℓ=5, the range is 5 through 7 and the lower bounds are 7,10,15. Smaller B and larger ℓ only strengthen the test. Larger n only increases u, and these example ranges already have u≥M.

## A single conservative min-cut for at most five isolates

Dropping the sharper minimum in the exact support lower bound gives
```
2F ≥ w²+(j−6)w+3h+2ℓ−ε.
```
Set h#=h+floor(2ℓ/3). Since w≥h+ℓ≥h#, the [selective-shadow proof](https://github.com/eliottcassidy2000/math/blob/e678e9a89f1e6951f186996566d2c8e3b1e0bcf0/research/erdos151_selective_shadow_cut_20261214.md) applies whenever h#≥1 and h#+j≥6.

To find a conservative certificate by a cut, keep the constant part A=2(e(T)−ceil(m/2))+Σ_{a in T}(d−deg(a)) and credit each discarded outsider z by c_z=min(3,|N(z)∩T|). Then ℓ≥A+Σ_{z∈Z}c_z, with the credits independent of the choice J. Maximize
```
3(h₀)+2A + 3d|J| − Σ_{z∈Z}(6−2c_z),    h₀=h(∅).
```
This is exactly the maximum cut score on Littlewood's closure network after putting capacity 3d on each source–isolate arc and 6−2c_z on each outsider–sink arc; every infinite arc still goes from an isolate to its shadow. These capacities are nonnegative because of the cap at three. If r≤5 and the score reaches 18, flooring once gives h#+j≥6, and j≤5 ensures h#≥1. This can give a certificate where the size-only cut fails. A failed conservative cut is not an obstruction to the exact contact-credit test.

Archive draws: [Zeckendorf missing mediators](https://github.com/eliottcassidy2000/math/blob/bf43e53e41a80db15bc8dc49950ab2098aaefad5/07-reflections/zeckendorf-non-consecutivity-pairing.md) for retaining the role of a removed site, [AMM entry reduction](https://github.com/eliottcassidy2000/math/blob/491ee67d6c4dc51048d89fec2e2ede4540d79f7c/04-computation/amm12592_entry_reduction_boxeph.py) for accounting for a boundary gain and boundary loss separately, and [Collatz coalescence pruning](https://github.com/eliottcassidy2000/math/blob/efebf786f3d49f76d40437cd00ad99c04ed07203/05-knowledge/results/collatz_record_coalescence_sieve_20261129/README.md) for dropping only information whose effect is controlled in every surviving bucket.
