# Two copies of (1,1,1,5): exact marked free-gluing decomposition

The [order-four metagraph census](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/research/order-four-metagraph-fibers-rank-guards-square-successor.md) gives the four unrooted path-presentation fibers with counts (1,1,1,5). Keep those four node names. Treating the counts as diagonal entries is an **explicit arithmetic carrier**; it is not an intrinsic bilinear form proved from tournament isomorphism. The [binary-shadow lifting theorem](https://github.com/eliottcassidy2000/math/blob/3d4b00da4e350f9bf495d792ea3fa64be08eba39/research/bott-eight-free-gluing-and-binary-shadow-classification.md) gives two rank-one gluings on a single marked block and no free one. Two copies have free gluings, but the way the two blocks interact is not unique.

Let each block be A_i=(Z/4)^4 with Q_i(x)=(x₁²+x₂²+x₃²+5x₄²)/8 modulo one. On A_1⊕A_2 use Q_1+Q_2. Count distinct subgroups with all physical coordinates named, not up to arbitrary relabeling. The exact decomposition of the free gluings is
```
binary shadow           # shadows    # integral free gluings
transverse (intersections 0)   24            3072
one line in each block         6              768
total                         30             3840
```
The first 3072 are graphs of anti-isometries between the full marked modules. Each of the other 768 meets each module in a cyclic group of order four. If both of those cyclic subgroups are prescribed, exactly **12** free gluings remain, two per linked shadow.

## The underlying finite matching problem

A free gluing has a dimension-four self-dual shadow C in F₂⁸ with weight divisible by four. Write W_i=⟨1111⟩ in each block and E_i=W_i^⊥. Inside a block the only nonzero vector of admissible weight is 1111. Also (proj_i C)^⊥=C∩F₂⁴_i, by self-duality; rank-nullity for projection onto either block then makes the two intersection dimensions equal. Therefore the cases are exactly 0,0 or 1,1.

* **Transverse:** C is the graph of a binary isomorphism f with wt(f(v)) ≡ −wt(v) mod 4. Every weight-one vector maps to a distinct weight-three vector; this permits at most 4! maps. All occur: compose any coordinate permutation with v↦v+(sum v)1111. This is a linear isomorphism and changes weight to its negative mod 4. Thus there are exactly 24 shadows.
* **Linked:** C contains W_1⊕W_2 and projects onto E_i in each block. In (E_1/W_1)⊕(E_2/W_2) it is the graph of an isomorphism between two anisotropic binary planes. Each nonzero quotient class has weight two in the quadratic read, so every isomorphism works. There are |GL₂(F₂)|=6. The preimage fixes the entire shadow. This is literally a matching of the three nonzero port names, not three independent identifications.

Every shadow contains the global all-ones vector in either case. The cited exact lift count is 2^(1+4·3/2)=128, giving the table.

## Why the physical intersections carry another mark

For a free L, its even kernel is 2C. In the transverse case each L∩A_i has both zero shadow and zero even kernel, so the projections identify L with each full block. Isotropy means the resulting graph map reverses Q. Conversely any such graph is a transverse free gluing.

In the linked case the even kernel in A_i is 2W_i. The local vector w_i equal to 1111 on block i and zero on the other always has a lift in L **supported on its own block**. To see this, take a lift w_i+2z in L. The quadratic-vanishing equation gives z·(1+w_i)=0 since the sum of the four labels on that block is 8. In words, z is even on the other block. The projection of C onto that block is exactly its even subspace E, so adding an element of 2C cancels that entire exterior correction. This proves the order-four local cyclic intersection, not merely an upper bound. On a single block there are eight possible cyclic subgroups of this kind (all 16 odd vectors, paired by global negation). Independent coordinate sign changes preserve the diagonal quadratic forms and all binary shadows, and act transitively on the eight local cyclic choices in each block. Hence the 128 lifts of each linked shadow distribute uniformly among 8²=64 pairs of marked cyclic intersections, two lifts per pair. That gives 12 once both cyclic interfaces have been supplied.

Thus stacking two copies can remove the free-gluing obstruction, but “the obstruction vanishes” does not specify the interface. In the matching chart the residual two-bit **frame** must still be shared before contraction, as in the [integral 9/4 tensor seam](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/integral_tensor_leg_separation_marked_smith_seam.md). This changes neither the four original tiling fiber cardinalities nor any asymptotic matrix-multiplication exponent.
