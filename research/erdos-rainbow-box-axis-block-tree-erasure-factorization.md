# A sharp recoverability test for trees of axis lines in the rainbow box

[Weil's real-noise bound](https://github.com/eliottcassidy2000/math/blob/06bc36c3ec6f26f0df1fbbb851c188bf87bd0ce0/research/weil-rainbow-box-sharp-real-erasure-stability.md) describes the worst pattern with fewer than s erased cells, where s is the shortest shore. Here the erased set can be much larger than s. The statement concerns recovery of the observable box array, not a presentation by face labels or any arithmetic rank.

Start from one erased cell. At each step add a block B containing its attachment cell p (already present) and m new erased cells along a line through p. The line must run along an axis i not used by an earlier block; the new cells change only that coordinate. Write ρ_i=−1/(n_i−1), D=∏_i(1−1/n_i). Then the normalized compression C=Q[E,E]/D of the interaction projector admits an exact unit-triangular factorization:
```
T C Tᵀ = [1] ⊕ ⊕_B (1−ρ_i)(I_m+ρ_i J_m).
```
In particular:
* The full array is recoverable **iff no block erases its entire line**.
* The nullity is exactly the number of full-line blocks, even if several meet at a cell.
* For a recoverable pattern, the precision C⁻¹ is the sum of the embedded inverses of the line-block covariances, subtracting a diagonal 1 at each attachment (once per later block). This is a sparse inverse supported on the erased axis cliques. The exact squared noise amplification is λ_max(C⁻¹)/D.

## Proof

For a new cell x, every old cell z has the same coordinate in the new axis as p. The sign and size of the tensor entry factor exactly:
```
C[x,z] = ρ_i C[p,z].
```
Subtract ρ_i times the previous attachment coordinate from each new coordinate. The resulting block is orthogonal to every old coordinate. Within that block the diagonal becomes 1−ρ_i² and every off-diagonal is ρ_i−ρ_i². These operations give the displayed congruence. Its block eigenvalues are 1−ρ_i with multiplicity m−1, and (1−ρ_i)(1+mρ_i) once. The latter vanishes exactly at m=n_i−1. Equivalently, in the invertible case the determinant is
```
det Q[E,E] = D^|E| ∏_B (1−ρ_i)^m (1+mρ_i).
```
The quadratic form of the inverse is the sum of the ancestral residual block energies plus the first-cell energy. The inverse for one full block including its attachment already contains the squared attachment coordinate, so adding the embedded block inverses subtracts precisely one copy of that square at each attachment. This proves the sparse precision identity. Finally, the square of the least retained singular value is λ_min(Q[E,E]) as in Weil's projection computation. The nullity is also the dimension of arrays supported entirely in the erased set: restriction to E identifies that kernel with ker Q[E,E].

## Example beyond the shortest-line threshold

In a 3×3×3 box, erase (0,0,0) and (1,0,0),(0,1,0),(0,0,1). Four erasures exceed the shortest line length. All three arms have one new cell; the center-to-arm normalized entries are −1/2 and the arm-to-arm entries are 1/4. Two eigenvalues of C are 3/4; the remaining two are (5±√13)/4. The exact amplification is √[27/(2(5−√13))], and recovery remains unique. In contrast, just three collinear erasures already fail. The four marked cells are also the three legs and common vertex of a coordinate tetrahedron: the tensor covariance distinguishes that placement from a line without a new count of queried cells.

## Archive connection

The [fixed-edge Paley trace table](https://github.com/eliottcassidy2000/math/blob/19121b25b78d3273e07dcd012cac430e89f2b7d5/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md) also has a sparse graph test for missing entries, but there the incidence is signless and an odd cycle can add rank. Here it is the exact multiplicativity at a named attachment that diagonalizes the residual constraints, and saturation of a single axis block consumes one direction. Neither structure asserts the same matrix governs BSD's height comparison.
