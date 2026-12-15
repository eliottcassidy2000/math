# Erasure resilience for numbered Newton companion reads

Extend the [balanced disjoint groups](https://github.com/eliottcassidy2000/math/blob/f6d4ff7a2dc852ae8be033d8b3eb959d4cd39a98/research/project04-farey-tags-optimal-several-newton-reads.md). Allow a named block to occur in several reads, with at most one channel for that block within a given read, but require each read to decode its assigned names on its own using the [Farey slot law](https://github.com/eliottcassidy2000/math/blob/b68a11dfb4f476f33bdbda6fbab15d9b2bf8ffcc/research/project04-named-newton-farey-companion-rank-law.md). Assume common block degree d, g names, M numbered reads and s marked read erasures. All depths are independent inputs. This is a self-decoding inventory model, not a lower bound for joint coding schemes.

If s<M, put h=s+1 and write hg=Mq+v, 0≤v<M. With S(n) the sum of the n cheapest slots of the available slope window (including any fixed base ramification), the exact minimum total and peak ranks are
```
d[(M−v)S(q)+v S(q+1)]     and     d S(ceil(hg/M)).
```
They are attained together. If g>0 and s≥M no bank works.

**Lower bound.** Every name must appear in at least h different reads. Otherwise erase all its reads and vary just that block's depth; every remaining answer is unchanged. At least hg incidences are thus necessary. For a given load, each read costs at least dS(load); the nondecreasing marginal slots make balanced loads optimal for total cost. The largest read must contain at least ceil(hg/M) names. These bounds do not multiply separately chosen budgets.

**Construction.** Put h consecutive slots for each name into a single cyclic list of hg slots, and assign slot j to read j mod M. Since h≤M each individual name has h different addresses, and the loads are q or q+1. Each read independently uses its cheapest available slots. After any s erasures every name still has a surviving self-decodable address.

This single argument also gives the exact pure report-noise cost in the same model if f surviving *whole reads* can be forged as arbitrary decoded depth vectors: replace h by 2f+s+1 and take a per-name majority of its surviving readings. The lower bound applies because if a name appears in at most 2f+s reads, two inputs varying that name differ in at most that many report addresses; erase up to s and split the rest between the two f-error allowances. Thus the correction budget is a count of distinct addresses, not additional companion copies inside a read.
