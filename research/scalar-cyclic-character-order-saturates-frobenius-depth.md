# Cyclic prime-power characters saturate the Frobenius depth budget

Contrast the [excess index for elementary-abelian marks](https://github.com/eliottcassidy2000/math/blob/635a13c1c47c54093766d160040e2a459844a8c5/research/scalar-repeated-prime-character-projective-mark-index.md) with the [incoming-depth maximal order](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb182053261532784e83239247e9d287ce6e8177/notes/project-zeros-scalar-frobenius-incoming-depth-maximal-order.md). For a cyclic group C_N, take one character value on each rational conjugacy class, indexed by element order d|N. **The rational character ring is exactly the maximal integral order for its rational Adams maps.**

First let N=p^k and let v_j be the mark on order p^j, 0≤j≤k. The p-power map sends j to j−1 (and fixes zero); all other prime maps fix each mark. By the depth theorem the largest order consists of tuples with
```
v_j−v_(j−1) divisible by p^(k−j+1),  1≤j≤k.
```
The primitive rational character of conductor p^a (1≤a≤k) sums the characters with that exact conductor. Its value at order p^j is φ(p^a) for j≤k−a, −p^(a−1) for j=k−a+1, and zero thereafter. To see this, subtract the sum of characters with conductor dividing p^(a−1) from the sum with conductor dividing p^a; each is a geometric sum of roots of unity. Thus its first nonzero difference is −p^a at j=k−a+1; the next difference is p^(a−1), if present, and all others vanish. In the normalized edge-difference basis the matrix is triangular with diagonal −1. The trivial character supplies the constant coordinate. Consequently every tuple in the maximal order already comes from an integral virtual rational character.

For N=∏p_i^k_i, the addressed grid is the product of these chains. The incoming depth for p_i along the i-th edge is unchanged while the other coordinates are held fixed. In the integral basis obtained by taking successive adjacent differences in each axis, an admissible entry is divisible by the product of all the corresponding edge weights: taking differences in other axes preserves the p_i conditions, and the primes are distinct. Conversely these mixed-coordinate divisibilities imply the fixed-slice edge conditions by summing back across the other axes. The basis tensor products of the cyclic prime-power rational characters are actual rational characters of C_N, and by the prime-power triangularity span this product lattice.

For example, C_9 already has the depth-forced modulus 9 on its rootward edge and saturates the order. C_3² has only a single-edge depth at each nonidentity mark, yet the rational character lattice still loses one factor of 3 relative to that maximal order. The two groups have equal order; the difference is chain versus projective incidence, not group size or the number of commuting Adams maps.

This is an integral scalar comparison. It does not identify the Project Zeros interpolation with a character-ring construction.
