# One erased flag probe: exact adaptive cost and the fixed singleton correction

The [four-flag noiseless price](https://github.com/eliottcassidy2000/math/blob/e6d20881352d472156589ffe0f08999fd42e9d82/research/gilbreath_first_penultimate_joint_four_flag_read_cost.md) and [fixed one-erasure price](https://github.com/eliottcassidy2000/math/blob/faaf60a578e52befb4ee9d91345498b7b93ce05f/research/ramanujan_gilbreath_fault_tolerant_four_flag_path_budget_20261215.md) concern queries of one label bit or one supplied adjacent gap XOR. Treat the tape as arbitrary binary data, and require distinct queries, with one visibly erased answer allowed. Neither estimate below asserts an independence law for actual primes.

## Exact adaptive one-erasure price for the four flags

Let k be odd, n=k+1 and h=2^popcount(n). The optimal worst-case adaptive cost is
```
k ≡ 3 mod 4:  2h+2;
k ≡ 1 mod 4:  3h/2+2.
```
In particular k=127 needs 6 (5 noiseless, 7 fixed with one erasure), and k=13 needs 14 (12 noiseless, 17 fixed with one erasure).

Let L be the minimum noiseless cost. Necessarily L+1 reads are needed: erase the first query, leaving at least L successful reads. More importantly, if the size-L noiseless bank is **unique**, then L+1 adaptive reads cannot suffice. On an execution without erasure a streamlined strategy must finish by L: otherwise the adversary erases its (L+1)-st query and leaves exactly the earlier transcript, which had not yet determined the flags. For linear queries on arbitrary tapes, whether a transcript determines its target depends on the queried linear forms, not the reported bits. Thus every error-free execution with budget L+1 must query the unique minimum noiseless bank. Erase the first query of that execution. The L successful reads would have to form a different optimal bank, impossible. The argument is for one *erasure*, not a wrong bit.

For k≡3 mod 4 the support consists of marked runs of length two or three, so query every marked label. If one is erased, take its gap XOR to any marked neighbor. The known neighbor supplies its label, giving L+1 as claimed. The gap query was not used already.

For k≡1 mod 4, the minimum uses the four-site zero-XOR blocks. Each all-marked zero-XOR component saves exactly one probe and needs at least four marks. To attain L=3h/2 **all** marked sites must therefore be partitioned into zero-XOR intervals of length exactly four; no other component can make up a missing saving. Starting at the beginning of each marked run forces the partition, hence the unique noiseless bank: the three internal gaps of each block, no labels. If an internal edge is erased, read one label in each of the two pieces of that block; the remaining differences then recover the block and its flags. This uses L+2 and meets the lower bound.

## Fixed banks with singleton runs

Here allow arbitrary vector masks at the label sites, and suppose at least one zero site is available on each outside flank. Let m count nonzero sites and R their consecutive runs. Merge any runs separated by just one zero site. Let I be the number of remaining blocks consisting of a single marked site. On these I sites form a path subgraph by joining successive such blocks **only if their intervening gap consists of exactly two zeros and contains no other block**. Let ν be its maximum matching size. The exact fixed one-erasure cost is
```
m+R+I−ν.
```
In particular a lone mark needs three queries. Two lone marks with exactly two zeros between them save one compared with protecting them separately.

In any selected-edge component containing a mark, at least two label anchors are necessary: without an anchor, or with only one, the one-cut prefixes/suffixes force all masks away from the anchor to vanish, and flipping the whole component then forces its mask to vanish as well. Two endpoint anchors suffice. Thus a covered component of length l≥2 costs l+1. Merge two components whose marked runs have zero or one intervening zero site whenever applicable: this never increases the cost, even if an earlier component had acquired padding. In a minimum bank one may therefore keep all initial runs intact and join across all one-zero gaps.

Relative to m+R, joining across a remaining gap of g≥2 zeros costs g−1. An unjoined singleton requires one zero of padding. All singletons can be padded independently because remaining gaps have at least two zeros (and the flanks are available). A group of l≥2 such blocks joined across wider gaps costs at least l−1 extra, and can save strictly over independent padding only if *all* l blocks are singletons and *all* their joins have g=2. Then it saves precisely one. Each profitable group supplies one edge of a matching, so total savings are at most ν. Choosing disjoint matched pairs attains ν. This derives the closed form without assuming that nonzero flags at different marked sites are linearly independent.

Exhaustive replay compared the formula with every distinct probe bank on all 120 nonempty scalar support masks of paths of lengths 3 through 8 with zero flanks. The enumeration uses the interval cut criterion from the fixed-bank proof: for each interval of nonzero output XOR count the selected internal label probes and the selected gap probes crossing its boundary, and require at least two. The vector-mask argument above is exact and does not rely on the scalar replay.
