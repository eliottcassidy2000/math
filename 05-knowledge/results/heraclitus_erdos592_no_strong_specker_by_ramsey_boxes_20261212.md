# No unrestricted strong Specker witness: finite Ramsey boxes

Dec. 12, 2026. **PROVED: HYP-2558's unrestricted strong-witness option is false in every finite dimension**, for the literal [THM-453 C/D](../../01-canon/theorems/THM-453-erdos-592-triangle-free-reframe-and-tile-dictionary.md) game. Every sufficiently large finite grid [t]^n in *any* triangle-free graph has an independent Cartesian 3×…×3 box, and hence its named-level binary subgrid. No algebraic hypothesis on the edge rule is needed. This proves finiteness of the unrestricted cutoff and does not identify its exact value. It does not imply the ordinary ordinal partition relation, nor solve the $1,000 problem.

## Direct finite proof

Let R_k(b;r) be the standard finite Ramsey number for a homogeneous b-set in an r-coloring of k-subsets. It is enough that
```
 t ≥ R_(2n)(4n; 2^((3^n−1)/2)).
```
For each sorted 2n-subset of [t], group its consecutive numbers into n ordered pairs. Encode a color vector indexed by the comparison patterns σ∈{<,=,>}^n with first non-equal sign <. For pattern σ, construct two tuples: in an unequal coordinate assign the two numbers in the required order, and in an equal coordinate use the smaller number twice. The vector records the edge bits of these tuple pairs. This is a finite coloring of 2n-subsets (there are (3^n−1)/2 components).

Choose a homogeneous 4n-set and partition it into n consecutive blocks of four. Use the smallest three numbers in each block as the allowed values for that coordinate. For any two tuples in this Cartesian box, an unequal coordinate needs just its two chosen numbers, and an equal coordinate can use its number and the reserved largest fourth number as padding. Hence the two tuples' edge bit equals the common vector's entry for their lex-oriented comparison pattern.

Every such pattern can occur between all three ordered pairs of three distinct tuples in the box. Within each coordinate, choose its three values in increasing order for <, decreasing order for >, and one constant value for =. Since the first non-equal coordinate has sign <, the three tuples themselves are lexicographically increasing. If that pattern's bit were an edge, those tuples would be a triangle. This rules out every edge bit, and the entire Cartesian box is independent.

The same argument works for K_q-free graphs with an independent box of side q and a homogeneous set of size (q+1)n. To force any prescribed finite side ℓ, replace the block length by max(q,ℓ)+1 and take the desired subbox. This is an elementary product-Ramsey use; compare [Graham–Spencer](https://fanchung.ucsd.edu/ron/papers/79_05_ramsey_product.pdf) for the general product method.

## Consequence and exact limit

[THM-453's strong witness](../../01-canon/theorems/THM-453-erdos-592-triangle-free-reframe-and-tile-dictionary.md) would have to destroy every binary subgrid. The box above is a valid binary subgrid even if each branch is permitted to choose its own coordinate values. The first two per coordinate alone suffice. Consequently no graph on N^n avoids them all, with no qualification on features, valuations, degree, or row invariance. This subsumes the feature obstruction for this specific fixed-shape conclusion, though [polynomial feature straightening](heraclitus_erdos592_finite_polynomial_feature_straightening_20261212.md) additionally gives an independent shape on a specifically controlled affine grid using the much smaller known gap cutoff.

This proof extracts a new finite box for each requested finite side. It does **not** produce a common coherent infinite Cartesian grid or a set of full ordinal type. Indeed Specker's ordinary negative relation already separates those two requirements at ω³. The analogous [THM-471 tower-miniature cutoff](heraclitus_erdos592_fixed_miniature_uniform_cutoff_20261212.md) handles a *different* finite grammar directly, with explicit much smaller numerical bounds. In both cases the actual prize still requires handling cofinal ordinal obligations inside one common coloring/independent set.
