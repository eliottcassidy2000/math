# Unit shells of all 267,392 marked four-copy glues

Combines [the mixed-exponent gluing census](ten-guard-four-copy-metabolizer-census.md) with [Hardy's staged norm-one classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797943693081549). All copies and cosets are named. The result is a unit-shell histogram, not a full isometry classification of lattices.

```
ternary rank d    norm-one vectors 0       2       4       6       8
0                                   0       0       0       0     128
1                                   0   14848    3072       0     512
2                              180096   56832   10752       0    1152
```

In particular not every integral unimodular glue splits off the four units of the staged construction. Some glues have no unit at all. Every norm-one vector contributes with its negative; distinct nonopposite units in an integral lattice are orthogonal, so the first column means no orthogonal Z summand and the other columns count it exactly.

## Bound the complete unit candidate list before enumerating glues

Use G and its adjugate from [the marked pairing](ten-guard-critical-pairing-and-index17-glue.md). A one-copy dual vector with integer pairing coordinates x has norm xᵀadj(G)x/189; if its norm is ≤1, Cauchy–Schwarz on each original basis vector gives |x_i|≤2. Enumerate the 625 coordinates. Label the class by (a,b) meaning a e₁+b(e₄−2e₃), with a mod63, b mod3; use adj(G)x mod189 to identify equal classes.

The smallest positive numerator is 51. The only ways to sum to 189 are one copy of 189 or one each of 51,60,78. This was checked by retaining all positive norms ≤1 in the 625-coordinate enumeration, then making the one-, two-, and three-term sums; four positive summands already exceed 189. The relevant nonzero vectors are uniquely specified by the following coset labels at the given norms:
```
51:  (19,1),(44,2)
60:  (50,2),(62,0),(41,1),(22,2),(1,0),(13,1)
78:  (10,1),(53,2)
189: (21,0),(42,0)
```
Thus there are only 8+4·3·2·2·6·2=584 actual candidate vectors. For a four-tuple, its order-nine coordinates are a_i·4 mod9, order-three coordinates b_i, and order-seven coordinates a_i·4 mod7.

## Reproduce the membership audit

For each primary glue at 3 use its data U,W,Phi and lifted basis (X_i,Y_i) as in the [previous census](ten-guard-four-copy-metabolizer-census.md). The following explicit finite loop reproduces how the histogram was obtained.
```
for each isotropic U ⊆ F3^4 of dimension d = 0,1,2:
 for each isotropic plane W ⊆ F3^4:
  fix ordered bases u_i and w_j
  for each d-by-2 matrix Phi over F3:
   choose Y_i with (Y_i · w_j) = -Phi_ij
   for each alternating d-by-d matrix A over F3:
    K_ij = -2 [5 (u_i · u_j)/3 + 2 (Y_i · Y_j)] mod 3
    B = K/2 + A mod 3
    choose r_i with (r_i · u_j) = B_ij
    X_i = u_i + 3r_i mod 9
    for each isotropic plane P ⊆ F7^4:
     count = 0
     for each of the 584 candidates (x,y,z):
      skip unless z is in P and x mod 3 belongs to U
      lambda = coordinates of x mod 3 in U
      (x',y') = (x,y) - sum_i lambda_i (X_i,Y_i)
      skip unless y' belongs to W
      beta = coordinates of y' in W
      count if (x'/3) · u_i = sum_j Phi_ij beta_j for all i
     increment histogram[d,count]
```
Here lifts u_i have integer digits 0,1,2 before the dot product divided by 3; that dot product is divisible by 3 by isotropy. Division of x' by 3 is from the divisible residue group in Z/9 to F3. Base choices do not affect the census. The divisibility of x' is guaranteed by the reduction test. For each d, column totals recover the independently proved counts 128,18432,248832. Another check is the residue-only unit split: d=0 has all eight individual units, d=1 has exactly two individual units before considering triples, and d=2 has none individually because its isotropic plane equals its orthogonal and contains no coordinate axis. The remaining contributions all come from the literal 51+60+78 triples.
