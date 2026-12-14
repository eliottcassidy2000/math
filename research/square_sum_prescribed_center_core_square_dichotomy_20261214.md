# When an induced family with prescribed centers has leading coefficient one

Fix distinct positive centers C₁,…,Cₖ. The centers themselves induce their usual square-sum graph, and we allow exactly that graph on the centers; off the centers the desired graph consists of r private subdivided arms at each center, with no edges between different arms. Write H_F(r) for the least largest label, allowing infinity if no embedding exists.

Then
```
H_F(r)/r² → 1  if and only if  C_i+C_j is nonsquare for every i,j,
```
where i=j is included. More explicitly, any square off-diagonal center sum forces liminf H_F(r)/r²≥64/49, and a square double forces liminf≥25/16. This complements the [infinite prescribed-center construction](https://github.com/eliottcassidy2000/math/blob/06c30ca346e26c7b641e04ca24f7023830a2e633/research/square_sum_infinite_prescribed_center_families_density_one_20261214.md). If one insists on a disjoint union even on the centers, an off-diagonal square already forbids an embedding; the quantitative obstruction here concerns the broader problem where the core edges are allowed.

## Sufficiency and independent banks

When all sums are nonsquare the [finite common-interval construction](https://github.com/eliottcassidy2000/math/blob/52c2fb2755970800c8f7b2f873ecf295c2782415/research/square_sum_fixed_center_families_shared_sharp_height_20261214.md) gives the upper asymptotic r². The lower bound follows from r distinct roots at any one center. In this case the core is automatically edgeless, and all prescribed centers can even share a single infinite density-one set of root indices, though the infinite and finite leaf-height claims are distinct.

## Off-diagonal square sums create a matching between the root charts

Suppose C_i+C_j=D² with D a positive integer and i≠j. For every positive integer t there is an exact identity
```
(2D+3t)²+(D+4t)²−(2D+5t)²=D² .
```
Its two roots are admissible through cutoff M for M/4−O_D(1) successive t, except at most finitely many invalid ports. Place the first root on the i-root copy and the second on the j-root copy. These conflicts form a **matching in the two marked root copies**, since the root maps are injective separately; equality of some numbers between the two copies does not invalidate that matching. For any candidate embedding, at least one endpoint per matched pair must be omitted: if the labels were the same this already violates injectivity, and otherwise their sum would be a square giving a forbidden cross edge. Hence the two chosen r-element root sets together have at most (7/4)M+O_F(1) roots. Using M=floor(√(H_F(r)+max C_i)) gives H_F(r)≥(64/49)r²−O_F(r). This argument does not presume a common root bank and does not require the core edge to be absent.

## Square doubles

If 2C_i is a square then C_i=2s² for some positive integer s, and restricting to its single star gives the [dyadic-path lower coefficient 25/16](https://github.com/eliottcassidy2000/math/blob/9e28cc763894949a2442caa05b7b3bc632ccc094/research/square_sum_twice_square_uniform_lower_and_residual_two_adic_paths_20261214.md). For a single center this and the [nonsquare density-one theorem](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) distinguish precisely whether the leading coefficient can be one. On the nonsquare side the [inverse-logarithmic secondary lower term](https://github.com/eliottcassidy2000/math/blob/6108e38a37bff85f539edf6358b401daa0981823/research/square_sum_nonsquare_center_balanced_matching_secondary_height_20261214.md) is compatible with that leading coefficient.

Thus the relevant obstruction for prescribed families is already in the marked port copies. Fast-growing private leaves do not repair an affine matching across different centers, just as they do not repair the affine matches at a single twice-square center.
