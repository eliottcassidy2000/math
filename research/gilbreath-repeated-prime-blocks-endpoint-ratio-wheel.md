# An exact relational wheel for repeated gap blocks

The [dyadic replication identity](https://github.com/eliottcassidy2000/abstract-structures/blob/572987bba2c90792d85dc4d04e2a5b2444d3115d/concepts/local-update-global-read/gilbreath-repeated-gap-blocks-dyadic-rigidity.md) repeats a coarse gap L times. Its prime guard says every prime p≤L+1 divides that gap. The following counts the whole local wheel for several such blocks sharing their endpoints.

Use k blocks, each of L consecutive equal increments, with coarse increments b₁,…,b_k allowed to vary. Work modulo an odd prime p and require every label on the expanded tape to be nonzero. For p≤L+1, all increments must vanish, so there are exactly p−1 assignments including the starting label. For p>L+1, from a nonzero input x, the L further sites are x+j b, 1≤j≤L. The L forbidden b values −x/j are distinct and nonzero. Hence exactly p−L increments are allowed, of which p−L−1 are nonzero. It follows that the number of complete assignments with exactly j nonzero coarse increments is
`(p−1) binom(k,j)(p−L−1)^j`;
the total is (p−1)(p−L)^k. This count does not treat the shared endpoint as independent of the adjacent blocks.

There is a stronger exact independence after changing coordinates. For p>L+1, keep each successive endpoint ratio ρ=(x+Lb)/x. Given the current label, this change is bijective on b. The allowable ratios are the fixed set
`R={1} ∪ {1−L/j : L<j<p}`.
The allowed starts and these k ratios can be chosen independently and determine the entire tape modulo p. In particular uniformly sampling valid assignments makes the ratios iid uniform on R even though the endpoint labels form a dependent multiplicative walk. Reversing a block gives ρ⁻¹, so R is closed under inversion. If p=L+2 is prime then R={1,−1}: all nonzero increments force sign reversal, so every endpoint belongs to the same two-label set {x,−x}. If p=L+3 is prime, R={1,−2,−1/2}. Those are exact near-threshold constraints beyond the primorial floor.

For a fixed starting and final label, the count is the number of products of k elements of R equal to their ratio. Equivalently it is `(1/(p−1)) Σ_χ χ(x_initial/x_final)(Σ_(r∈R)χ(r))^k` by finite multiplicative-character orthogonality. This identifies the dependent wheel law with a named transition operator; when L is dyadic the integer coarse difference identity is available separately. Neither a modular walk nor that identity supplies actual consecutive prime blocks.
