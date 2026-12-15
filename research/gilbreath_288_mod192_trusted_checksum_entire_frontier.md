# All trusted-modulus and fresh-label tradeoffs on the mod-192 guard

The [mod-192 chart](https://github.com/eliottcassidy2000/math/blob/ca1a4265a31628080a648e65857e6e64c394c73f/research/gilbreath_288_mod192_one_checksum_exact_hot_support.md) has recipient j in the integer interval [−264,280] and precisely two failures −135,104. As [Lagrange shows](https://github.com/eliottcassidy2000/math/blob/67b06feacad1505b44211415169e226432bcf294/research/gilbreath-288-mod192-fresh-aggregate-residue.md), a trusted aggregate residue can supply j mod M by reading the full label-sum residue mod 192M. Local reads must be physically fresh; allow e wrong local replies and s marked erasures and write D=2e+s+1. Below the aggregate is trustworthy and its acquisition cost is not counted as a local read.

## Sharp smallest modulus; a modulus can do the whole decision

The smallest modulus in this scalar-residue family permitting all 543 good placements to be kept is

    min(D,239).

For M<min(D,239), the bad placement −135 and good placement −135+M have the same residue and differ at just M<D local sites. They cannot be told apart even with the whole fresh transcript. For 2≤M≤238 the two bad placements lie in distinct residues, and distinct placements in a residue are at least M apart, so M≥D suffices. For M=239, the rejecting residue consists of just the two bad placements, and every other residue is good: **no local reads at all**, for every fault budget. This is special to the offset span; it would fail if the chart included either next congruent endpoint (−374 or 343). For M≥416, all bad residues are also verdict-pure. At M=1 the original unconditioned problem is recovered and is feasible for all 543 goods only at D=1, taking three adaptive or four fixed reads.

More generally, for 2≤M≤415 with M≠239, **all 543** can be kept iff M≥D. For M>239 in that range, the same witness −135+M is available and good.

## Price of local reads after the trusted residue

For every feasible 2≤M≤415 other than 239 the exact worst-case prices are:

| Aggregate modulus M | Most difficult bad residue | Adaptive local reads | Fixed local reads, chosen after the residue |
|---|---|---:|---:|
| 2…176 | bad point and good placements on both sides | 3e+2+s | 2D |
| 177…415, excluding 239 | bad point and good placements on one side | D | D |

Within a bad residue, the nearest good on each existing side is exactly M away. The physical comparison blocks between the bad point and each nearest good contain M distinct equivalent labels. Thus the one-sided problem reduces to fault-tolerant binary testing and the two-sided one reduces to three alternating bands. The respective exact budgets are D and 3e+2+s. Repeats in the abstract strategy can be implemented by fresh labels until further nominal answers are already forced by majority; M≥D. The lower bounds restrict back to the nearest representatives. An outside residue with no bad point costs zero immediately.

## Precommitting the local bank even before the trusted residue

Each bad/nearest-good side forces at least D reads inside its own length-M integer threshold block. There are
```
k(M) = [M≤129]+[M≤415]+[M≤368]+[M≤176]
```
such blocks, from the left exterior, left facing, right facing, and right exterior sides, respectively. Only the two facing blocks can overlap, and only if both exist. Their intersection has size
```
o(M) = [M≤368] · max(0, min(239, 2M−239)).
```
Consequently the exact fixed cost **before** the residue is

    k(M) D − min(D, o(M)).

Choose as many shared sites as possible up to D and fill each deficit with other sites inside the corresponding required block. There is no benefit from a third use of a site because all other blocks are disjoint. The shared sites still count as distinct physical label reads; the saving is reuse across two *alternative* trusted-residue branches. For instance at M=D=121 the facing blocks share 3 sites, so the precommitted price is 360 rather than 363; the post-residue fixed price is 242. The displayed cost formula excludes the three verdict-pure regimes M=239, M≥416, and any individual pure residue.

**Dictionary.** The [fresh retention frontier without a trusted aggregate](https://github.com/eliottcassidy2000/math/blob/ad53cabde311c644af23e1f3b33ff5cea3611c88/research/gilbreath_288_mod192_multiple_lies_and_fresh_retention.md) pays by discarding ambiguous integer placements. Here the trusted residue keeps them but buys a smaller candidate class; at one modulus it groups exactly the two rejecting indices. [Bounded residue lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) motivate checking the actual span, not assuming that larger modulus gives monotonically fewer local reads. The [Frobenius raw-bank example](https://github.com/eliottcassidy2000/math/blob/a417c1a1697d1a908e5786795f6c9791d65dc436/research/project11_hinge_nine_raw_reads_three_phase_classification.md) gives a different branch-conditioning phenomenon. No infinite prime statement or cheap trusted acquisition is implied.
