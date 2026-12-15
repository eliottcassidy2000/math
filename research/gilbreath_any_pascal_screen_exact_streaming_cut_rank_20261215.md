# Exact streaming memory for any binary Pascal screen

This extends [the dyadic lost-syndrome count](https://github.com/eliottcassidy2000/math/blob/fc1ecc430177c3e2dfc54974be2b54daaf546013/research/nemenyi_gilbreath_dyadic_strip_exact_lost_syndromes_and_memory_20261215.md) to overlapping equations at arbitrary depths. Obtain the consistent affine system Ax=b over F₂ from [the global binary Pascal screen](https://github.com/eliottcassidy2000/math/blob/e6d471164cae93e88806973a8e52628fb89eddaf/research/gilbreath_exact_global_binary_screen_by_pascal_syndrome_20261215.md), or any equivalent projected set of constraints on the bits actually being read.

Split columns at a streaming cut, A=(L|R). The exact number of live states for a deterministic exact recognizer at that cut is 2^k, where
```
k = rank(L)+rank(R)−rank(A).
```
There may additionally be a rejecting sink. In bit terms the live memory is k bits; counting the sink as an ordinary state may require one more bit. The formula measures states at a specified cut, where its time index is known independently.

Proof: the partial syndrome is Lx_L. The attainable ones that have a completion are im L ∩ (b+im R). This is a nonempty affine coset of im L ∩ im R, with the dimension claimed by the rank formula. Two distinct syndromes have disjoint possible suffix sets, since the suffix must satisfy Rx_R=b−Lx_L. Therefore they are distinguishable. Equal syndromes have exactly the same suffix set and can be merged. Choosing a basis for each cut intersection gives the matching decoder: update the partial syndrome with the next column and reject if it cannot be completed. The proof works in any symbol field with q^k replacing 2^k.

For the disjoint dyadic syndromes k is precisely the number of equations crossing the cut. In a general screen, counting crossing equations overstates memory when they are dependent in the cut state. For example over F₂ the constraints x₀+x₂=0, x₁+x₂=0 both cross the cut after x₁, but both live rows share the same future syndrome, and one bit suffices after rejecting prefixes with x₀≠x₁. The cut rank is independent of the presentation of the constraint system. It applies to a certified binary zone, not to arbitrary integer-height folds or the unknown infinite wall.
