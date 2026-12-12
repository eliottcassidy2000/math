# A coherent ternary relabeling, and what the Smith clocks cannot see

This joins three different tests from the same neighborhood: [Kaczynski's Smith-power clock marginals](./kaczynski_cycle_clock_smith_power_marginal_hierarchy_20261212.md), [Euclid's affine repairs in a fixed inverse group chart](./euclid_collatz_elliptic_affine_optimal_repair_all_depths_morse_20261212.md), and [Euler's marked-label carry cost](./euler_fixed_label_frobenius_repair_pell_and_nonsplitting_20261212.md). The categories of admissible changes are different.

## One fixed Collatz word admits exact coherent conjugacy

A prescribed shortcut word with r≥1 odd steps is the map f(x)=a x+b on Z₃, with a=3^r u and u=2^(−k) a 3-adic unit if the word length is k. Work with the prescribed map, not the rule that chooses words by parity. It has unique fixed point c=b/(1−a). Put H(c)=0, and otherwise

    H(x) = u^(-floor(v₃(x−c)/r)) (x−c).

Then **H f = [3^r] H**, where the latter multiplier acts in the additive group, or equivalently as a power map in any marked inverse tower of cyclic groups of order 3^m.

Proof: translation sends f to x↦3^r u x, which raises every finite valuation by exactly r. The exponent in H therefore drops by one and cancels u. Multiplication on each valuation shell is by a unit, preserving distances within that shell. Points in distinct shells have difference valuation equal to the smaller valuation, also preserved. Hence H and its inverse are isometries and descend compatibly to every ternary precision. At modulus 27 this identifies the entire rooted functional graph, not just image sizes, for every fixed word with the same odd count (and all r≥3 give constant maps). For r=1 the centered graph has fixed root, two additional children of the root, then three children per non-root internal vertex for two more levels. It is not a statement about simultaneous normalization of all words: the even and odd branches have different fixed points and the even branch is a permutation.

The coordinate change is generally not differentiable at the fixed point: along x-c=3^(nr), the difference quotient is u^(−n). Its successive differences have constant 3-adic norm |u^(−1)−1| unless u=1. In fact the chain rule forbids *any* differentiable conjugacy with nonzero derivative there when u≠1, since it would imply a=3^r. This is why a coherent prefix-preserving conjugacy need not contradict affine optimal-repair failure in a fixed chart. In the straight centered additive labels one can also count the pointwise mismatch exactly: ax and 3^r x coincide at 3^min(m,r+v₃(u−1)) of the 3^m addresses. At r=1, k=1, m=3, this gives 3 fixed-address agreements, versus 27 after this change of both input and output coordinates. This is a different comparator from Euler's marked relative permutations and Euclid's affine optimizers.

## Smith clocks of arbitrary finite maps: exact separation

Let Q be the integer pushforward matrix of any finite map f:X→X: each basis e_x goes to e_f(x). Let C be the periodic set and choose L at least the maximum tail length and divisible by the permutation order on C. Then Q^L is an integral commuting projection onto Z^C. The complementary lattice has explicit basis e_x−e_f^L(x) for x∉C. In this basis Q splits into P (the permutation on C) and N (nilpotent on the complement). Consequently for all d,s≥1 and r≥0 the integral Smith form of
[
Q^r(Q^d-I)^s
]
is the Smith form of (P^d−I)^s plus exactly |f^r(X)|−|C| unit factors and |X|−|f^r(X)| zero factors (combine units and sort into Smith order).

Indeed P^r is unimodular, and I−N^d is unimodular by its finite geometric inverse. For the residual N^r block, Q^r itself has all nonzero factors 1: each occupied output row has a unit column and its image is the coordinate sublattice on f^r(X). Since P^r contributes |C| units, the claimed residual form follows. In particular every test (Q^d−I)^s is completely blind to the trees apart from their total number of vertices. Adding Q^r gives only the image ladder, not the branching.

Worked counterexample on seven vertices: each map has a fixed root with two non-root children and four grandchildren. In one, distribute the grandchildren 3+1 across the two parents; in the other use 2+2. Both have image sizes 7,3,1,1,…, identical periodic set, and identical mixed Smith tests for all d,s,r, but the largest non-root indegrees are three versus two. Thus unlike the contraction charts above, general maps are not classified by the rank ladder. A marked in-neighbor count detects the missing data immediately.

Sharp size follow-up: four vertices suffice and are necessary for indistinguishable non-isomorphic finite maps under the entire mixed Smith family. One fixed root has two children, one with a child itself; the second shape has one child with two children. Both have image sizes 4,2,1,1,… and a fixed root. For n≤3 the probe family identifies the image ladder (compare ranks at d=1) and the cycle lengths (for unrestricted d, rational nullity after subtracting the total transient count is the sum of gcd(d,cycle length), whose divisor transform determines the lengths). Given these and at most three total vertices the tail is unique: at most one tail vertex unless there is a single fixed point, in which case the only two-edge possibilities are the fork and chain and the image ladders distinguish them. The seven-state example above additionally keeps the depth census fixed.

Archive links: Rule30 finite-map image ladders (survival counts, not full trees); the 3–4–5 norm-one unit table and C₂₇ (same group at the right precision); and dyadic hidden-digit / trace-clock filtration (local compatible relabeling need not be affine). Neither the same-precision group identification nor these integral blocks supply comparison across different primes.
