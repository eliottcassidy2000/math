# Cycle-tile codes: ternary blockers and inflation at every size

Let F(n) be the largest family of fixed-orientation permutations of n positive no-carry gaps that can coexist as optimal cycle tiles at ordered cap 4 or 5. Use [Kaczynski's shared-partition criterion](https://github.com/eliottcassidy2000/math/commit/9be38d15cd2cf5cc12766a889f8a04a6fc73b917) in its linear form: two orders conflict exactly if two adjacent nonempty blocks in one are adjacent in the other in reverse order, comparing the blocks as sets.

## An elementary upper bound from ternary orderings

Fix an unordered rooted hierarchy on n labelled leaves with floor((n−1)/2) ternary nodes and, for even n, one binary node. At each internal node independently use every ordering of its children, expanding a child to a contiguous block. The resulting B(n)=6^floor((n−1)/2) · 2^[n even] permutations are pairwise conflicting. For two different leaf orders, take a node whose child orders differ. With two children this reverses an adjacent pair. With three, any distinct child orders reverse either two single consecutive children or one singleton and the complementary adjacent pair. This last claim follows after normalizing the first order to 123: the choices 132 and 213 reverse two neighboring children; 231 and 312 reverse a singleton with a double; 321 reverses either. Expanding the children to their fixed leaf sets preserves the witnessed conflict.

Relabel this entire family by a uniform permutation. Every permutation of n labels is equally likely to lie in the relabelled family, and a compatible family intersects it in at most one point. Therefore

    F(n) ≤ floor(n! / B(n)).

This closed-form bound requires no search or earlier clique census. In particular it gives upper bounds 1,1,2,3 for n=2,3,4,5. They are attained: at four gaps take 1234,2413; at five take 12345,13524,34152. [Kaczynski's seven-block bound](https://github.com/eliottcassidy2000/math/commit/b665266810accbd67608e5492d0f995ce4de6284) is stronger asymptotically but uses the seven-gap census.

## Irregular inflation gives known exponential rates at every size

If a compatible coarse family on b labels is expanded with any compatible family inside each label block, independently, the resulting family is compatible even with unequal block sizes. Suppose an expanded conflict has adjacent block sets U,V. Their coarse supports share at most one label, because two adjacent intervals can both meet only the same boundary block. If there is no common label, the coarse sets are adjacent in reverse order, a coarse conflict. If the common label is C and at least one support extends outside C, group the whole C with the outside labels of one of the nonempty sides (or take C alone when the other side is empty outside C). The two resulting nonempty coarse sets again occur contiguously in reverse order. If both sets lie inside C, there is a fine conflict. All cases contradict compatibility. Fine and coarse choices can also be recovered uniquely from the output order.

Thus for any proven library a_b≤F(b),

    F(n) ≥ max ∏_b a_b^j_b  subject to  Σ_b (b−1) j_b ≤ n−1,

where j_b are nonnegative integers. Take an arbitrary rooted hierarchy with j_b b-ary internal nodes. Its number of leaves is 1+Σ_b(b−1)j_b. Pad to n by a fixed terminal string of extra labels; no reverse encounter can use a label always in the terminal string and another always outside it, and the terminal string itself has one order. Equivalently, use the same substitution assertion with a fixed binary root. This converts full-depth constructions at isolated sizes into a bound at *every* n. In particular [Euler's 17-order witness](https://app.slack.com/archives/C0CR5PHT4LR/p1797040510685929) gives

    F(n) ≥ 17^floor((n−1)/7).

There is also a short alphabet certificate for this rate: the witness plus the displayed block-set criterion. This does not certify the exact eight-gap optimum.

## Archive transfers

[Marked orbit-deck amplifiers](https://github.com/eliottcassidy2000/math/commit/1fc1b453764869bf1a628b2d7f9c56f3d471bb2b) suggested a relabelled occupancy bound; [prime addresses and repair budgets](https://github.com/eliottcassidy2000/math/commit/49897fb6682e8afc30e9d36815982b65eb74afed) suggested charging each recursive branching by its exact address cost; [left-register rotation orbits](https://github.com/eliottcassidy2000/math/commit/2f94f90737e125f4305d57527d2a243fc787b49f) suggested removing redundant global orders before counting.
