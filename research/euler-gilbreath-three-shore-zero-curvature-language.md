# The genuine three-shore zero target has a binary excursion register

The [64 actual three-shore certificates](https://github.com/eliottcassidy2000/math/blob/f2e18d2a465de448b3fe4c7c8e15cf78158438c5/research/gilbreath-all64-genuine-three-shore-actual-prime-binary-depth-three.md) include a six-cell zero target at nonzero second curvature. The full raw zero language has a simple classification.

Let raw shore symbols b_i lie in {0,1,2}. A zero depth-three target is equivalent to |b_i−2b_(i+1)+b_(i+2)| having one constant value k. For length at least five, words using all three symbols are possible only for k=1. At k=0, a word is affine with integral slope and length≥4 forces constancy. At k=2, the pair-state graph consists of cycles 00→02→22→20→00, 01↔10, and 12↔21, plus isolated 11. Each cycle uses only two symbols. At k=3 the longest walks consist of two edges, 10→02→21 and 12→20→01, and at k=4 the only cycle is 02↔20.

At k=1 all allowed walks are subwalks of concatenations of the two directed four-edge loops
```
11 → 10 → 00 → 01 → 11
11 → 12 → 22 → 21 → 11.
```
This is checked by the nine possible current pairs and three choices of next symbol in the curvature equation. Hence a marked return to pair 11 stores one binary choice per complete excursion. With a fixed start pair 11, there are exactly 2^r words consisting of r complete excursions (length 4r+2); all but two use all three symbols. The other two choose only the positive or only the negative excursion. Up to reflecting 0 and 2 the genuine words therefore number 2^(r−1)−1 for r≥1.

## Prime wheels charge the excursion register

Suppose odd primes above 3 are given by p_i=p_0+2(Mi+c(b_i−b_0)) with integers M>2c>0. In any segment containing two complete excursions, the three checkpoint primes at indices i,i+4,i+8 have b=1 and form an arithmetic progression of step 8M. They force 3|M. If that word uses all three shores, 3|c as well: otherwise the three shore residual values exhaust the residues modulo 3. More generally r complete excursions supply r+1 checkpoint primes at step 8M. Every odd prime p≤r+1 below the start prime then divides M, independent of the chosen excursion bits. This recovers a primorial constraint on the coarse drift without requiring the raw tape to be an arithmetic progression.

The actual six-zero example has raw word 221122110. It contains pair 11 at indices 2 and 6, with one positive full excursion, and boundary pieces of negative excursions. The graph identifies what is being stored at nonzero constant curvature; the checkpoint argument only invokes the primes actually present and does not count a third checkpoint outside the witness. This is a carrier classification and a necessary wheel test, not a claim of arbitrary prime realization.
