# Ballot sharpening for Collatz's persistent table mark

Write Tε(n)=n/2 on even n and (3n+ε)/2 on odd n. In a nonrepeating segment call a gap between consecutive odd shortcut times a defect if its length is even. A segment with no defects is called marked. Equivalently its interior zero runs have even length, as in the [persistent mod-3 interval theorem](https://github.com/eliottcassidy2000/math/blob/312024453a59e239b2c867f51d0d05c1ca28d3e8/research/ramanujan_collatz_persistent_table_orbit_entropy_0629.md). This definition does not impose the mod-3 condition at the first odd source.

Put α=log_3 2, p=2α/(1+α), and β=((1+α)/2)H₂(p)=0.629127435969…. For a marked segment, finite or infinite, the number of its heights in **any translated interval** of length X is
```
O(X^β / (log X)^(3/2)).
```
The implied constant is uniform in the segment and sign. For a segment with at most r defects the same estimate holds multiplied by r+1 (and one may also use the [general-orbit bound](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md) without this factor). In particular, if an infinite nonrepeating orbit eventually stays marked, then Σ_j A_j^(−β)<∞ at the critical power without a logarithmic weight, where A_j is its bare shortcut multiplier.

## Ballot bound in tile time, not ordinary time

Use the [symmetric two-ended checkpoint rule](https://github.com/eliottcassidy2000/math/blob/dcc1e65c739970a873ffd22e5fca01d2646d9899/research/collatz-two-ended-return-barriers-sharp-logarithmic-occupancy.md). With k=floor(log₂ X), the uncharged words satisfy S_t=o_t−αt>−d−2 log_3(1+min(t,k−t)) throughout and S_k>−d. Here o_t is the odd count through ordinary time t. An uncharged word contains a one as soon as k is sufficiently large. Drop its initial and terminal zero-run remainders u,v∈{0,1}. The remaining word is uniquely a concatenation of tiles 1 and 00, of total ordinary length k'=k−u−v. The center-walk increments of the tiles are 1−α and −2α. Probabilities p and 1−p center them exactly. The moving-wall estimate in the linked symmetric checkpoint proof applies to these increments as well: its only input besides mean zero and bounded overshoot is an O(1/sqrt(m)) largest-atom bound on increment sums, which the binomial tile count supplies. Its upper-wall version applies also to the negative of these increments.

Fix u,v and the number o of ones, so the target tile endpoint is s=o−αk'>−d and there are exactly N=(k'+o)/2 tiles. After j tiles, the elapsed physical time from the nearer appropriate end of that block is at most 2j+1, allowing for an end remainder. Hence the first-block tile walk stays above −d−O(1)−2 log_3(1+j) and the last-block reversed walk from target s stays above the corresponding wall relative to s. Divide the N tiles into three independent blocks of comparable sizes, using the left reference for the first and the right reference for the last. The moving-wall bounds are O(1/sqrt(N)) and O((1+d+s)/sqrt(N)), respectively. The middle block must supply exactly one tile count conditional on the outer blocks, so costs O(1/sqrt(N)) by the binomial atom bound. Since k'/2≤N≤k', the probability of a feasible path for this target is O((1+d+s)/k^(3/2)).

The inverse probability of any tiling at this target is exactly
```
p^(-o)(1−p)^(-(k'−o)/2) = 2^(β k') (sqrt(1−p)/p)^s.
```
The parenthesized factor is strictly below one (indeed p²>1−p). Summing over the unit-spaced endpoints s>−d and the four remainder choices proves that the uncharged marked words number O(2^(βk)/k^(3/2)). Each parity word has at most three representatives in a translated interval of length X by uniqueness of its residue mod 2^k.

## Uniform induction and finite or damaged segments

Omit the final k positions when the segment is finite. Their cost O(k) is negligible, and it ensures every checkpoint image remains in the original marked segment. Charge the first failing checkpoint as in the [unrestricted ballot proof](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md), grouping endpoints by time and exact odd count. It is enough that the summation of relative target lengths raised to power β converges: the time sum is Σ_(t=1)^k (1+min(t,k−t))^(-2β), bounded by twice the corresponding infinite sum, and the cohort sum at each time is geometric in the deficit in the odd count. Since 2β>1, choose d to absorb all large target intervals; those of length O(X^η) for fixed γ<η<1 cost o(X^β(log log X)^2/(log X)^(3/2)) times the inductive constant. The same proof works uniformly for finite marked segments because it only maps into the same segment, not to a new mark selected at the arrival. For r defects cut immediately before the right odd arrival of each offending gap; each resulting segment is marked and the bounds add, with no image ever charged across a cut.

For an eventually marked orbit the [signed product comparison](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) and uniform occupancy give a contribution O(m^(-3/2)) to Σ_j A_j^(−β) in dyadic height band m. The density-one logarithmic gain at j^(1/β) improves to every exponent below 3/(2β). None of this shows that a general orbit eventually has a persistent mark, nor that a persistent escape exists or is impossible.

## A second return mark: parity of the lag minus the odd count

Take two odd vertices in a nonrepeating orbit separated by k shortcut steps. Write r for the number of odd departures between them and b for the number of defective gaps. Summing the r gap lengths modulo two gives
```
k − r ≡ b (mod 2).
```
This is a second constraint on the integer numerator in the [ternary return-phase test](https://github.com/eliottcassidy2000/math/blob/d8a44dddb4fb657a3fb23226c93aec4a016515a4/research/collatz-signed-return-bohr-test-and-ternary-mantissa.md): if the two heights and the remaining carry imply |r−αk|≤δ<1/2, then
```
dist((1−α)k, b+2Z) ≤ δ.
```
For a marked block b=0. In this case the candidate lags at a fixed tolerance δ have natural density δ rather than 2δ, by irrational circle rotation. This counts admissible lag residues, not actual returns. Allowing either parity of b recovers the original test, so the refinement is conditional on a genuinely retained mark. Merely reading the same two heights in base two supplies no independent test: the bare base-two discrepancy r/α−k is exactly the base-three discrepancy multiplied by 1/α.
