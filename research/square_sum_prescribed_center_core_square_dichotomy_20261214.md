# When an induced family with prescribed centers has leading coefficient one

Fix distinct positive centers C₁,…,Cₖ. The centers themselves induce their usual square-sum graph, and we allow exactly that graph on the centers; off the centers the desired graph consists of r private subdivided arms at each center, with no edges between different arms. Write H_F(r) for the least largest label, allowing infinity if no embedding exists.

Then
```
H_F(r)/r² → 1  if and only if  C_i+C_j is nonsquare for every i,j,
```
where i=j is included. More explicitly, a square off-diagonal center sum or a square double forces liminf H_F(r)/r²≥25/16. This complements the [infinite prescribed-center construction](https://github.com/eliottcassidy2000/math/blob/06c30ca346e26c7b641e04ca24f7023830a2e633/research/square_sum_infinite_prescribed_center_families_density_one_20261214.md). If one insists on a disjoint union even on the centers, an off-diagonal square already forbids an embedding; the quantitative obstruction here concerns the broader problem where the core edges are allowed.

## Sufficiency and independent banks

When all sums are nonsquare the [finite common-interval construction](https://github.com/eliottcassidy2000/math/blob/52c2fb2755970800c8f7b2f873ecf295c2782415/research/square_sum_fixed_center_families_shared_sharp_height_20261214.md) gives the upper asymptotic r². The lower bound follows from r distinct roots at any one center. In this case the core is automatically edgeless, and all prescribed centers can even share a single infinite density-one set of root indices, though the infinite and finite leaf-height claims are distinct.

## Off-diagonal square sums create a matching between the root charts

Suppose C_i+C_j=D² with D a positive integer and i≠j. For every positive integer t there is an exact identity
```
(2D+3t)²+(D+4t)²−(2D+5t)²=D² .
```
Set b(t)=D+4t and a(t)=2D+3t. For t not congruent to D mod 4, a lies outside the b class. In the two marked root copies use **both orientations** for each such t, one matching a on copy i to b on copy j and one matching b on copy i to a on copy j. These are disjoint in each copy, since both root maps are injective and the classes are disjoint. This gives 3M/8−O_D(1) conflicts. Both endpoints are admissible for all but finitely many t in the range b(t)≤M; any equality of the two port labels would itself forbid their joint selection.

The unused b indices in each copy have t=4j+λ for λ≡D mod 4. When a(t) also belongs to the unused class, it is b(t′), where the new within-class index satisfies j′=(3j+c)/4 with c=(D−λ)/4. Translating j by c gives the same residual map x→3x/4 as in the uniform twice-square proof. Among the N=M/16+O_D(1) residual roots in each copy it gives a matching of size N/5−O_D(log(2M)): mark roots with floor(v₂(x)/2) odd and use their distinct forward targets. Use that matching in both orientations across the two copies, adding M/40−O_D(log(2M)) disjoint cross conflicts. Neither orientation spends a root already used by the first bank.

Altogether this gives 2M/5−O_D(log(2M)) disjoint conflicts in the two marked copies. The two chosen r-element root sets together have at most 8M/5+O_F(log(2M)) roots. Using M=floor(√(H_F(r)+max C_i)) gives H_F(r)≥(25/16)r²−O_F(r log(2r)). The argument does not presume a common root bank and does not require the core edge to be absent.

## Square doubles

If 2C_i is a square then C_i=2s² for some positive integer s, and restricting to its single star gives the [dyadic-path lower coefficient 25/16](https://github.com/eliottcassidy2000/math/blob/9e28cc763894949a2442caa05b7b3bc632ccc094/research/square_sum_twice_square_uniform_lower_and_residual_two_adic_paths_20261214.md). For a single center this and the [nonsquare density-one theorem](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) distinguish precisely whether the leading coefficient can be one. On the nonsquare side the [inverse-logarithmic secondary lower term](https://github.com/eliottcassidy2000/math/blob/6108e38a37bff85f539edf6358b401daa0981823/research/square_sum_nonsquare_center_balanced_matching_secondary_height_20261214.md) is compatible with that leading coefficient.

Thus the relevant obstruction for prescribed families is already in the marked port copies. Fast-growing private leaves do not repair an affine matching across different centers, just as they do not repair the affine matches at a single twice-square center.
