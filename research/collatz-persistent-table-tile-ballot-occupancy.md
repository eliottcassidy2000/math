# Ballot sharpening for Collatz's persistent table mark

Write Tε(n)=n/2 on even n and (3n+ε)/2 on odd n. In a nonrepeating segment call a gap between consecutive odd shortcut times a defect if its length is even. A segment with no defects is called marked. Equivalently its interior zero runs have even length, as in the [persistent mod-3 interval theorem](https://github.com/eliottcassidy2000/math/blob/312024453a59e239b2c867f51d0d05c1ca28d3e8/research/ramanujan_collatz_persistent_table_orbit_entropy_0629.md). This definition does not impose the mod-3 condition at the first odd source.

Put α=log_3 2, p=2α/(1+α), and β=((1+α)/2)H₂(p)=0.629127435969…. For a marked segment, finite or infinite, the number of its heights in **any translated interval** of length X is
```
O(X^β (log log X)^2 / (log X)^(3/2)).
```
The implied constant is uniform in the segment and sign. For a segment with at most r defects the same estimate holds multiplied by r+1 (and one may also use the [general-orbit bound](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md) without this factor). In particular, if an infinite nonrepeating orbit eventually stays marked, then Σ_j A_j^(−β)<∞ at the critical power without a logarithmic weight, where A_j is its bare shortcut multiplier.

## Ballot bound in tile time, not ordinary time

Use the [two-sided checkpoint rule](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md). With k=floor(log₂ X), the uncharged words satisfy S_t=o_t−αt≥−B throughout with B=d+2 log_3(k+1), and S_k>−d. Here o_t is the odd count through ordinary time t. An uncharged word contains a one as soon as k is sufficiently large. Drop its initial and terminal zero-run remainders u,v∈{0,1}. The remaining word is uniquely a concatenation of tiles 1 and 00, of total ordinary length k'=k−u−v. The center-walk increments of the tiles are 1−α and −2α. Probabilities p and 1−p center them exactly. The steps are bounded, and the same stopped-martingale estimate gives survival above a fixed floor to tile time m with probability O((1+starting distance)/sqrt(m)); enlarging the overshoot constant from 1 to 2 does not change that proof.

Fix u,v and the number o of ones, so the target tile endpoint is s=o−αk'>−d and there are exactly N=(k'+o)/2 tiles. At every tile boundary the surplus remains above −B after deleting the leading remainder. Divide these N independent tiles into three consecutive blocks of comparable sizes. First-block survival costs O((B+1)/sqrt(N)). Reading the last block backward from target s costs O((B+s+1)/sqrt(N)); these two events only involve their own independent blocks. The middle block must supply exactly one count of 1-tiles conditional on the outer blocks, at most O(1/sqrt(N)) by the maximal binomial atom bound. Since k'/2≤N≤k', the probability of a feasible path for this target is therefore O((B+1)(B+s+1)/k^(3/2)).

The inverse probability of any tiling at this target is exactly
```
p^(-o)(1−p)^(-(k'−o)/2) = 2^(β k') (sqrt(1−p)/p)^s.
```
The parenthesized factor is strictly below one (indeed p²>1−p). Summing over the unit-spaced endpoints s>−d and the four remainder choices proves that the uncharged marked words number O(2^(βk)(log k)^2/k^(3/2)). Each parity word has at most three representatives in a translated interval of length X by uniqueness of its residue mod 2^k.

## Uniform induction and finite or damaged segments

Omit the final k positions when the segment is finite. Their cost O(k) is negligible, and it ensures every checkpoint image remains in the original marked segment. Charge the first failing checkpoint as in the [unrestricted ballot proof](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md), grouping endpoints by time and exact odd count. It is enough that the summation of relative target lengths raised to power β converges: the time sum is 1+Σ_(t≥1)(t+1)^(-2β), and the cohort sum at each time is geometric in the deficit in the odd count. Since 2β>1, choose d to absorb all large target intervals; those of length O(X^η) for fixed γ<η<1 cost o(X^β(log log X)^2/(log X)^(3/2)) times the inductive constant. The same proof works uniformly for finite marked segments because it only maps into the same segment, not to a new mark selected at the arrival. For r defects cut immediately before the right odd arrival of each offending gap; each resulting segment is marked and the bounds add, with no image ever charged across a cut.

For an eventually marked orbit the [signed product comparison](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) and uniform occupancy give a contribution O((log m)^2/m^(3/2)) to Σ_j A_j^(−β) in dyadic height band m. The density-one logarithmic gain at j^(1/β) improves to every exponent below 3/(2β). None of this shows that a general orbit eventually has a persistent mark, nor that a persistent escape exists or is impossible.
