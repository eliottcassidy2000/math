# Even-XOR periodic tapes cannot have a local deletion repair

The [odd-XOR deletion rule](https://github.com/eliottcassidy2000/abstract-structures/blob/6815dfddd89c26d37d52da1b187b521b133c9353/concepts/exact-vs-noisy-traces/weighted-four-phase-wheel-matcher.md) repairs a bad half-gap bit by merging one period plus one successive gaps, removing one period of vertices. The XOR condition is essential, even if arbitrary intermediate phase changes are allowed.

Fix a marked primitive periodic binary target w of period m and **even** period XOR. Deleting internal vertices while keeping both original endpoints means partitioning the original gaps into consecutive blocks and replacing each block by its XOR. A valid repaired word must agree with the same starting target phase, and its length must be congruent to the original length modulo m to preserve the ending phase. Then any odd number of defects is impossible to repair: the total XOR is unchanged by deletion, whereas adding or removing full even-XOR periods does not change the target total.

Two defects are already enough to rule out a uniform bounded-cost repair. Let exactly two defects be at positions i<j. Let ℓ be the largest agreement length of the primitive periodic word with any nontrivial rotation, maximized over starting phase (ℓ=0 if m=1). A valid endpoint- and phase-preserving repair deleting D vertices must satisfy

    j−i−1 ≤ (ℓ+2)D + ℓ.

Here ℓ≤m−2 for m>1: two distinct rotations with identical total number of ones cannot disagree in just one bit per period.

## The obstruction between the two defects

In the clean interval strictly between the defects, suppose there are more than ℓ consecutive untouched singleton gaps. Their incoming phase after deletion must equal the original phase, by the definition of ℓ. At the boundary just before that run, the number of already deleted vertices is thus a multiple of m. But the original prefix through that boundary contains exactly one defect and the corresponding cleaned prefix contains none. A sum over full periods with even XOR cannot reconcile their XORs. Since that boundary is retained, deletion preserves the prefix XOR exactly. This is a contradiction.

Every merged block of b≥2 consecutive gaps costs b−1 deletions and covers b≤2(b−1) original gaps. Across the interval between the defects, at most 2D positions belong to merged blocks, and there are at most D+1 runs of unmerged gaps. Each such run inside the interval has length at most ℓ. Adding these two counts proves the inequality, without any requirement that the intermediate blocks preserve the phase separately. In particular D grows at least linearly in the separation for fixed w.

If one adds the stronger **local** restriction that every merged block has length 1 modulo m, there is an exact answer for two defects: both must be absorbed by the same merged block, because the new defect status is the sum of the old defect bits. The smallest possible D is then m·ceil((j−i)/m), provided the strip contains an interval of length D+1 including both defective positions. If not, no such local repair exists. For example the even-XOR primitive tape 0011 cannot repair a lone flipped half-gap bit with fixed endpoint phases. This says nothing about where defects arise in real prime strips.

The proof uses the same marked-boundary principle as the [fixed trace audit](https://github.com/eliottcassidy2000/abstract-structures/blob/b717aef3a174fb69cd248568e24798bae6344822/concepts/exact-vs-noisy-traces/gilbreath-parity-trace-arbitrary-fault-fixed-bank.md), but gives a different law: deducing a defect's phase does not imply it can be removed by a short physical contraction.
