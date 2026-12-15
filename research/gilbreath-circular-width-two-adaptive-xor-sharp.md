# A circular width-two wall test really saves one adaptive XOR

[Cauchy's circular-window degree](https://github.com/eliottcassidy2000/math/blob/f8bcf0489eaedbaf980731ce5bb48e1384e04eae/research/gilbreath-circular-window-parity-degree-and-seam.md) gives degree n−1 for even w and (w+1)|n, and n otherwise. The exceptional lower bound is sharp for **w=2 at every length**, and also for every even w on the shortest exceptional ring, n=w+1. These are strict separations from adaptive *coordinate* queries. The proof uses actual branch choices, not just a canceled full-support coefficient.

Let x₀,…,x_(n−1) be binary on the ring and require every width-w window to meet a 1. For w=2 this is absence of adjacent zeroes. On a path of length L, the width-two depth is L−1 for L≡1 mod 3 and L otherwise, with lengths zero and one costing zero (as in [the open-window formula](https://github.com/eliottcassidy2000/math/blob/ff76a2b6e19c35075b7826c76b86376bf19bb5de/research/gilbreath-sliding-window-exact-adaptive-xor-cost.md)). In the construction below this path subroutine can use individual reads: query the second cell; if it is one remove it and the first, and if zero check both neighbors and remove the three. The two-cell path is a single OR.

## Width two: a two-junction tree

If 3 does not divide n, use the degree lower bound and read all n bits. For n=3 the function requires two ones; query x₀⊕x₁ and then either x₀ (equal pair) or x₂ (unequal pair). Now suppose n≥6 and 3|n.

1. Query x₀⊕x₁. If it is zero, read x₀. Two zeroes reject. Two ones leave an unrestricted path of length n−2, with n−2≡1 mod 3, so the worst total is 2+(n−3)=n−1.
2. If x₀,x₁ are opposite, query x₂⊕x_(n−1). If these second endpoints agree, read x₂. Two zeroes reject because they flank an opposite pair. Two ones leave the inner path of length n−4≡2 mod 3, so the worst total is 3+(n−4)=n−1.
3. If the second endpoints are also opposite, the two seam edges are both legal iff x₀=x₂. Query that XOR and reject on mismatch. On a match, read x₂ to identify the zero endpoint of the remaining path, and verify that its one inward neighbor is 1. The two old endpoints and this forced neighbor leave an unrestricted path of length n−5≡1 mod 3, giving at most 5+(n−6)=n−1 reads. For n=6 the final one-cell path costs zero.

The degree lower bound makes every case exact. The two junction queries only learn which pieces can still fail; they do not reconstruct all individual bits. This is the same cyclic Fibonacci legal-mask family after complementing the bits, but it is a decision budget rather than a fiber count.

## Shortest exceptional ring at any even width

When n=w+1 is odd, every window omits exactly one site. The predicate is simply “at least two ones”. Query the parity of any pair. An opposite pair leaves an OR over the other n−2 bits, costing at most n−1 in all. For equal bits, query one of them. Two ones accept, and two zeros reduce to the same problem on n−2 (still odd) sites. Induction starts at n=1, where the answer is always false and costs zero. The degree lower bound again gives exact depth n−1.

## Individual reads are strictly worse on every exceptional ring

For any exceptional w and n, an adaptive coordinate strategy's first position can be answered 1. It eliminates all clauses incident to that site and cuts the ring to an open width-w path of length n−1. Since n−1≡w mod (w+1), the open path has degree and coordinate depth n−1. The total is n. Thus on the two classes above the one-bit saving genuinely requires a non-coordinate query. No claim is made here about adaptive XOR tightness for w≥4, n> w+1 in the exceptional congruence.

The replay checks every binary input through length 15 for the width-two tree and the odd shortest-ring tree, including their realized worst-case depths. This is a finite boundary model, not a premise about prime periodicity or a proof of the infinite wall.

## Other archive mechanisms

- [Cyclic Fibonacci fibers](https://github.com/eliottcassidy2000/math/blob/f0bb179f266ced795fdf500229b72a6eb9d4b2d6/research/gilbreath-cyclic-fibonacci-fiber-halving-register.md) retain an exact residue-class parity register after closing a seam. Here a different two-junction register suffices for testing legality.
- [Necklace stabilizers and Lucas cokernels](https://github.com/eliottcassidy2000/math/blob/05c5d4362e48e4ac776e08e1d14a1057d4cf3e67/05-knowledge/results/stabilizer_necklace_kernels_20261028/README.md) show why a cyclic clock cannot be forgotten. Here breaking a seam still leaves orientation information to resolve.
- [Odd-cycle conflict independence polynomial](https://github.com/eliottcassidy2000/math/blob/04e35c36132e078e2196fe3d1bb5066cd7d3d272/04-computation/h_polynomial_ocf_bridge_s28.py) compares a legality graph to a polynomial readout. Here the Boolean polynomial gives the lower bound and a separate query tree attains it.
