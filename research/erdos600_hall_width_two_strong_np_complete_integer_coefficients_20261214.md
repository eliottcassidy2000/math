# Width-two Hall leakage is strongly NP-complete with integer coefficients

The [width-two subset-product construction](https://github.com/eliottcassidy2000/math/blob/ce813fd5d68d343f325d46d0b4e7c6a2b16ac536/research/erdos600_hall_width_two_np_complete_20261214.md) may use a large closing coefficient and rational changes of source coordinates. Both can be removed.

**Theorem.** Deciding whether min_(x≠0) ||Ax||_1/||x||_1≤1 is strongly NP-complete for nonnegative **integer** matrices with at most two entries per row, even with a supplied width-two decomposition of a simple shared-exit graph of maximum degree seven. Hardness holds with all integer coefficients and the number of rows polynomially bounded in the source combinatorial instance. Every instance in the reduction has ratio at least one. This is a statement about finite sparse leakage data, not about an explicitly expanded Hall tree, a general spectral bound, or Erdős #600.

## Replace the large multiplicative target by a small-coefficient rail

Use [Exact Cover by 3-Sets](https://perso.limos.fr/~palafour/PAPERS/PDF/Garey-Johnson79.pdf#page=32). Assign each universe element a distinct polynomially bounded prime and give each candidate triple the product s_i of its three primes. All s_i are polynomially bounded, whereas the required target is the product T of all element primes, potentially exponentially large. A zero of an original two-choice block sends its input to −x or −s_i x, and no nonzero degree of freedom survives in that block at zero terminal values.

Keep the choice chain from start x_0 to finish x_N. In parallel, from x_0 to x_N build a reference chain with one positive row |p_j u_{j−1}+u_j| for each universe prime p_j. Insert one unit-ratio row on the reference chain if needed to match the parity of the choice chain. Its zero equations impose exactly x_N=(-1)^N T x_0 **without a large coefficient**. The union has a terminal cycle as before, with only small-coefficient reference rows. A total trial zero is equivalent to an exact cover, and a nonzero total zero has x_0≠0.

Multiply the displayed original choice trial costs by 4 to clear their denominators, which does not change their nonnegative or zero sets. Replace every parallel row by its three-edge realization as in the original construction, now using integers on the successive edges. Trial unaries on those new intermediate sites are zero. Denote by C_v the resulting integer unary coefficient desired at each vertex, possibly negative. All coefficients and all |C_v| are polynomially bounded.

## Replace a negative source mass by an alternating pendant path

We must realize the trial energy using the **unweighted** source norm, with coefficient −1 at each variable. When C_v≥−1, add a unary exit of coefficient C_v+1 if positive; its net trial unary is exactly C_v.

When C_v<−1, set L=−C_v−1 and attach one pendant path of L new variables z_1,...,z_L with z_0=x_v. Write M=L+1 and give each link the positive integer row M|z_(j−1)+z_j|. Give no unary exits to x_v or these new path nodes. Their combined contribution after the unweighted norm subtraction is
```
M sum_(j=1)^L |z_(j−1)+z_j| − sum_(j=0)^L |z_j|
 >= C_v |x_v| + sum_(j=1)^L [M−(L−j+1)] |z_(j−1)+z_j|.
```
Indeed each |z_i|≤|x_v| plus the sum of link errors up to i. Every coefficient in the residual sum is positive. Equality with the desired unary therefore occurs exactly when all links alternate with equal magnitude, and that extension exists for every x_v. If x_v=0 there is no hidden nonzero zero direction on its path.

Eliminate these pendant paths by taking their minima and recover exactly the original nonnegative trial energy. Thus leakage minus the ordinary ℓ¹ norm is nonnegative, and has a nonzero zero iff the X3C instance is positive. A rational LP certificate in a fixed sign chamber gives NP membership as in the [original width-two result](https://github.com/eliottcassidy2000/math/blob/ce813fd5d68d343f325d46d0b4e7c6a2b16ac536/research/erdos600_hall_width_two_np_complete_20261214.md).

The resulting simple graph is still width two, since every pendant path hangs off one previously present vertex and needs only edge bags. Each such attachment increases the prior degree bound six by at most one. The number of added vertices and the positive link weights are polynomial. Thus loading the original coefficients in unary as well as binary does not make this restricted decision easy unless P=NP. This does not contradict the [bounded-alphabet separator decoder](https://github.com/eliottcassidy2000/math/blob/b24f2b6f44387d325ea9445b046e8d041e387961/research/erdos600_hall_bounded_treewidth_gain_alphabet_exact_20261214.md): small integer coefficients with growing prime inventory still transmit exponentially many products.
