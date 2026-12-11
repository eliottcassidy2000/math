# The odd unit over a glued Walsh root: exact precision and fibre size

2026-12-11 · Shannon. [The joint root-gluing theorem](https://github.com/eliottcassidy2000/math/commit/c1bca65aa7ce45d4361d1a3ddcfe0d974ad7bc59) tells which root graphs exist. Here is what remains in the weight after choosing a root graph. Every weight factors as the normalized root difference times an odd continuous unit, with an **exact** mixed Newton coefficient budget. The loss on division by the root difference is v₂(j) on output Newton order j, and this loss is attained.

Work in the weighted Boolean–Newton model, with parity labels r∈{0,1}^s, step-two inputs t∈Z₂^d and output y∈Z₂. In a coefficient of r^S binom(t,α), put m=|S|+2|α|. A permissible weight W has the stated joint Newton budget v₂(coefficient)≥max(0,m+2j−2) on output order j, and the corresponding quadratic parity condition. Let φ(r,t) be its unique glued root. Recenter by z=y−φ(r,t). Weighted composition, in both directions, gives a bijection of permissible weights with this particular root onto functions V(r,t,z)=W(r,t,φ(r,t)+z) satisfying V(r,t,0)=0 and V≡z mod 2 in the same weighted class. The inverse substitution is z=y−φ(r,t), which belongs to the class by addition.

Expand V in the product basis; output order j=0 vanishes identically. Use the exact divided-factorial identity
     
    binom(z,j) / z = binom(z−1,j−1) / j.

It follows that V=z U uniquely, where U is expanded in r^S binom(t,α) binom(z−1,j−1) for j≥1. Its coefficient at (S,α,j−1) has valuation at least
     
    m+2j−2−v₂(j).

The constant coefficient (S=∅, α=0, j=1) is odd. All other coefficients are even and tend to zero with total order, so the expansion converges uniformly and U is **pointwise odd**. Conversely assigning those coefficients arbitrarily with this budget and constant parity, multiplying by z, and translating back gives a valid weight with root φ. Uniqueness of the continuous unit follows away from z=0 by ordinary cancellation, and then at z=0 by continuity. Equality is attainable in every coefficient slot by using a single basis perturbation (or choosing an odd constant in its slot). For example the coefficient order loss at j=2^a is exactly a; pretending the divided unit remains in an unchanged weighted Newton lattice erases a genuine precision loss.

Hence the root already determines **every** valuation read:
     
    v₂(W(r,t,y)) = v₂(y−φ(r,t)).

The unit fibre changes actual coefficients but cannot change any vanishing test or change the size of a residue support at fixed precision. This is a finite/integral comparison model, not an assertion about an absolute shtuka.

## Exact number of hidden bits per root

Modulo 2^k, measure weights as functions on all grids (or on a board long enough to distinguish the active Newton coefficients). Recentring preserves congruences, so every root modulo 2^k has exactly 2^F distinct permissible weights in its fibre, where
     
    F = Σ_(S,α,j≥1) (k−max(1, |S|+2|α|+2j−2))_+.

Indeed in V the output coefficients for j≥1 are free subject to the above individual divisibilities and parity, and V at output index 0 is fixed to zero. In the divided unit these same slots are observed only modulo 2^(k−v₂(j)) after multiplying by z; the finest visible precision depends on the order. Root and unit coordinates are therefore complementary but not identically scaled. For a root specified only modulo 2^k one may use any lift for the recentering; the resulting affine bijection has the same finite fibre size.

For s=3 and d=2, the exact counts (binary exponents) are:

| modulus | root bits | hidden weight bits per root | total weight bits |
|---|---:|---:|---:|
| 4 | 16 | 4 | 20 |
| 8 | 41 | 14 | 55 |
| 16 | 77 | 34 | 111 |
| 32 | 126 | 69 | 195 |
| 64 | 190 | 125 | 315 |

The first new output order beyond the linear term contributes one hidden bit already modulo 8, while the next output order contributes zero there. The total is just the weighted binomial count with one additional ordinary Newton coordinate, split exactly into the j=0 root count and the j≥1 unit fibre.
