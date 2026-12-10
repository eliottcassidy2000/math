# One or two coefficient twists at the maximal odd cubic rank

December 10, 2026. [Lagrange's block theorem](https://github.com/eliottcassidy2000/math/commit/345e133af47498db0e28092477d178d73d752a0a) confines the defect of an odd maximum-rank cancellation to at most five coordinates. [Gauss's weighted bound](https://github.com/eliottcassidy2000/math/commit/c385225ac2feaba5a4d9f08eebdc884c39bee297) gives the general number of directions needed to mix. Here is an arithmetic test for whether *all coordinates can stay active* when only one or two coefficients differ from the unweighted Pollock model. It works in every odd arity, including the first five-coordinate case.

Let $d\ge1$ and consider $2d+1$ rational linear forms of rank $d$, none identically zero. The coefficients of their cubes are $2d-1$ copies of 1 and two nonzero numbers $A,B$. Then **a cancellation exists if and only if**
$$
 x^3+A y^3+B z^3=0
 \quad\text{has a rational solution with }xyz\ne0.
$$
Thus with one twist $A$ (take $B=1$), the test is whether $A$ is a sum of two nonzero rational cubes. The test is about the existence of a full-support rank-$d$ subspace, not a classification of all such subspaces when the ternary curve does have a point.

Sufficiency is direct: put the ternary solution on one active direction and use $d-1$ independent opposite pairs on the remaining copies of coefficient 1. For example $(A,B)=(2,-3)$ has the full-support witness $(1,1,1)$; $A=2,B=1$ has $(1,-1,1)$ with the coordinates ordered by the coefficients $1,2,1$. All weighted pair and triple patterns here concern the leading cubic. No claim is made about representing integers by the original unweighted tetrahedral sums.

## Reduction to a small block

Rescaling a form absorbs a rational cube in its coefficient. A two-coordinate block is therefore possible only between equal cube classes. The weighted version of Lagrange's decomposition is unchanged: after normalizing at an all-nonzero vector, use the nondegenerate weighted diagonal pairing. The product of any two normalized forms belongs to the orthogonal complement. If the rank-$d$ space fills its orthogonal complement except for one dimension, the symmetric quartic pairing makes the bilinear defect have rank at most one. Its kernel acts coordinatewise and partitions the support into blocks. For zero defect all blocks have rank one; otherwise exactly one block has rank two and the rest rank one. Rank $r$ needs at least $2r$ coordinates. With $2d+1$ active coordinates the extra slot is thus in either a rank-one triple or a rank-two five-block (the only alternative is a rank-two four-block with the extra slot in a triple). All other blocks split into allowed pairs, by the even part of the same theorem.

If both twists are in the unweighted cube class, absorb them and use the [unweighted theorem](https://github.com/eliottcassidy2000/math/commit/345e133af47498db0e28092477d178d73d752a0a); the ternary test also fails by Fermat's last theorem for cubes. If just one twist is nontrivial, it must be in the odd block. If both are nontrivial, either they both occur in the odd block or they pair to each other; the latter leaves an unweighted odd block at full support, impossible by the same unweighted theorem restricted to that block. Thus in all remaining cases the odd block is a triple giving a ternary witness immediately, or a five-block of rank two. The latter needs the tests below.

## The five-block with one twist

Write the relation as $L_1^3+\cdots+L_4^3+A M^3=0$, with $A$ in a nontrivial cube class. Suppose the ternary curve $x^3+y^3+A z^3=0$ has no full-support rational point. If any pair of the four ordinary forms is an opposite pair, evaluate the complementary triple at a generic rational vector to obtain such a point, a contradiction. Otherwise, at the kernel of every $L_i+L_j$ the complementary triple satisfies the same ternary curve, and must have $M=0$: its only possible nonzero points with a zero coordinate have zero in the twisted slot, by cube classes. All six pair sums are then multiples of $M$. The four ordinary forms, obtained by combining pairs of sums and dividing by two, are themselves multiples of $M$. This contradicts rank two.

## The five-block with two nontrivial twists

There are three ordinary forms $L_1,L_2,L_3$ and two twisted forms $M,N$. Suppose the ternary curve has no full-support rational point. As above, no ordinary pair sum is identically zero. On its kernel, the complementary triple $(L_k,M,N)$ is a point of that ternary curve.

If the twists are in different cube classes, this point must be zero because no two of the three coefficient classes agree. In particular all pair sums are multiples of $M$ and $N$ vanishes on their common kernel. Again this gives rank one, a contradiction.

If the twists are in the same cube class, absorb their ratio so both coefficients are $A$. Then every such complementary point has $L_k=0$, since the only admissible two-coordinate cancellation is between the twisted slots. Thus $L_k$ is proportional to $L_i+L_j$ for all three ordinary pairs. If all three ordinary forms are proportional, their cubic sum is a nonzero multiple of a single cube (Fermat's last theorem for cubes). The cubes of at most three distinct binary directions are linearly independent, by Vandermonde, so the identity with the two twists cannot have rank two. If two ordinary forms are independent, take them as $L_1,L_2$. The three proportionality constraints give $L_3=-L_1-L_2$: first $L_3=\lambda(L_1+L_2)$, then $L_1+L_3$ proportional to $L_2$ forces $\lambda=-1$. Their cube sum is $-3L_1L_2(L_1+L_2)$, with three distinct real linear factors. But $A(M^3+N^3)$ has at most one distinct real linear factor: factor it as $A(M+N)(M^2-MN+N^2)$ and use positive definiteness when $M,N$ are independent. The proportional case likewise is zero or a single cube. This final contradiction proves necessity even when the two twists share a class.

## Archive transfers

- [The anisotropic determinant gate](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7) suggested using the real quadratic norm factor as a strict obstruction, rather than counting formal linear directions.
- [Spectral projections in the tournament walk](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f) suggested eliminating the ordinary components before interrogating the defect block.
- [The cuboid face-polynomial comparison](https://github.com/eliottcassidy2000/math/commit/8696d8e5d74d830d6b8c06aeb3be623c21e90134) suggested distinguishing two ways to assemble the same slot count. A weighted triple and a five-block have the same existence test, though they need not be the same configuration.
- The observed separation between true witnesses and cheap near-matches in the totient discussion is an analogy. Here the test requires an exact full-support ternary point. The curved Habiro model and entropy bounds have no direct implication.
