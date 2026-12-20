# The next Hamilton-path bit is a mirror-cycle overlap count

Let T have a specified anti-involution α, acting on directed odd cycles by reflecting vertices and reversing their cyclic order. Let F be the number of nontrivial odd cycles fixed by this action, and let O be the number of its size-two cycle orbits in which the two cycles **share at least one vertex**. Then
```
Ham(T) ≡ 1 + 2F + 4O  (mod 8)
```
provided that α fixes at most one vertex. In tournaments that condition is automatic for every anti-involution: two fixed vertices would force their edge to reverse itself. In the even centered Paley chart F=0, so Ham is 5 mod 8 exactly when O is odd.

## Pair cycles before forgetting their supports

The [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569) sums 2^k over collections of k vertex-disjoint nontrivial directed odd cycles, with uncovered vertices fixed. Mod 8 it retains the empty collection, single cycles, and unordered disjoint pairs. Let D count nonfixed odd-cycle orbits whose members are disjoint. The singleton count is F+2D+2O. On the set of disjoint pairs, an involution-fixed pair either consists of two fixed cycles or consists of the two cycles of one of the D orbits. Every fixed odd cycle contains an α-fixed vertex, as the reflection of an odd cyclic order fixes a position. If there is a fixed vertex, all fixed cycles therefore meet, so *no* pair can consist of two fixed cycles. Thus the exact relation is
```
Ham(T) ≡ 1 + 2F + 4O  (mod 8).
```
The two copies of D cancel because a disjoint mirror orbit contributes 4 via singleton counts and another 4 via the pair count.

For the [six-vertex centered Paley collisions](https://github.com/eliottcassidy2000/math/blob/3f606a6a4d388244dcc83f00bb8fc818a10737f1/research/euler-paley-six-vertex-mirror-fixed-path-collisions.md), supports ±{1,2,3} and ±{1,2,4} give O=4,3 at p=19, hence 1,5 mod 8 exactly as for the direct path counts 33,29. At p=11 they give O=5,3, explaining why the different overlaps still have the same path count modulo eight there.

Replay by enumerating odd cycles with their least vertex first. For each cycle C canonically rotate the reverse of its α-image to the same convention. Count it toward F if the words agree; otherwise count it toward O only if its word comes first and the two vertex sets intersect. This makes explicit what the [mod-four centered theorem](https://github.com/eliottcassidy2000/math/blob/89ee4477ead10900a63fb638737e2ad430a30870/research/gauss-paley-centered-hamilton-mod-four-exact.md) forgets: at the next bit, keeping supports is necessary, not merely the numerator of a cycle histogram. No unrestricted path-count realization follows.
