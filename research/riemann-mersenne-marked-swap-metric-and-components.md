# The marked Mersenne swap metric and its cheap components

Use the [exact adjacent trade cost](https://github.com/eliottcassidy2000/math/blob/7bbba9d415ad11af52d10bfa9a0620d60f96d236/research/tournament-mersenne-adjacent-swap-exact-repair-distance.md) within one odd m rainbow leave clock. Pin the step-one edge at address zero, and never swap across or move that edge. Every remaining packing is encoded by the order of n=m−1 distinct layers 1 through m−1.

**The shortest cumulative replacement cost between two orders is the weighted sum of their discordant pairs.** For layers i,j give the pair weight 2^e−1, where e is the even cyclic gap modulo m. Any path must swap every discordant pair at least once. Conversely insertion sort toward the target exchanges only discordant adjacent pairs, exactly once each. Thus the swap diameter is
```
(m−2) Σ_{e=2,4,…,m−1} (2^e−1)
```
and is attained by reversing all unpinned layers. For each e there are m pairs on all labels and m−2 after deleting label zero.

The metric is not distance between the resulting sets of triangles. At m=5, orders (0,3,4,2,1) and (0,1,2,4,3) pay 54 along every shortest swap route, but direct comparison of their interval-inverse packings replaces only 25 triangles. That direct comparison need not pass through valid intermediate packings. This is the marked-route counterpart of the archive's [Young-boundary two-polarity read](https://github.com/eliottcassidy2000/math/blob/22a21c7f9360c88f1e27055e7f9659ab7c5f7b9e/research/riemann-doubled-two-polarity-apex-recovers-young-boundary.md): a global difference need not reveal the cost of retaining order at each intermediate move.

## Allow only the cheapest (three-for-three) moves

The cheap pairs have layer difference ±2 mod m. On all m labels they form a cycle, and removing layer zero leaves an n-vertex path P_n. In the graph of orders, a component is exactly an acyclic orientation of the complement of P_n: orient every expensive pair according to its order. Cheap swaps preserve this orientation. Conversely two words with the same orientation disagree only on cheap pairs, so the same insertion sort connects them using only cheap moves. Any acyclic orientation extends to a word by taking a topological order.

By [Stanley's acyclic-orientation identity](https://www-math.mit.edu/~rstan/pubs/pubfiles/18.pdf), the number of components is
```
C_n = Σ_{k=0}^{floor(n/2)} (−1)^k binom(n−k,k) (n−k)! .
```
Indeed, every colour class in the complement of a path is a singleton or one edge of the path. A colouring with k paired classes chooses a k-matching of the path and injectively colours its n−k classes, giving the corresponding term of the chromatic polynomial before evaluation at −1. The first counts at m=3,5,7,9 are 1,8,258,14664. Moreover C_n/n! tends to e^(−1): each term of this normalized sum tends to (−1)^k/k!, and its magnitude is bounded by 1/k! even before taking the limit. This counts anchored cheap-move components, not the affine isomorphism classes of the unmarked packs.

The 54 versus 25 comparison can be replayed by forming the two sets with the [all-length inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/ba166b967b5592f174b52372625f29db1e6a0d46/abstract-concepts/mersenne-rainbow-leave-all-odd-lengths-exact-interval-inverse.md). The numbers of removed triangles per layer, in order 0,…,4, add to 25, whereas all six unpinned pairs reverse and incur their full trade weights.
