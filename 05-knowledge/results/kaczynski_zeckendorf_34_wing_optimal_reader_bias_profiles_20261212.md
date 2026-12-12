# The 34-wing optimal reader has two nonzero biases, not one

In the 89=55+34 split, [the optimal universal mean-reader](https://github.com/eliottcassidy2000/math/commit/22596c374289ead98af3788d672d00d6795ff8ad) uses 56 masks on the first wing and 36 on the second. [Euler](https://github.com/eliottcassidy2000/math/commit/bb9fbd214193c4d4aa8083a5b914051d8df045b5) proved the first wing has a unique nonzero bias up to sign. The 34-contact wing is different: its possible nonzero common means, up to sign, are exactly **1/18 and 1/6**. The row profiles in both cases are forced. Thus the two smaller charts have different admissible biased seams.

## A codimension-two sign completion is forced

Let B be the 36 by 34 sign bank, with orthogonal columns and common sum s. The complement Gram matrix G=(36I−BB^T)/2 is positive semidefinite, rank two, with diagonal 1 and integer entries. In a representation by unit vectors in R², every inner product is −1,0, or 1. Thus the vectors lie on two perpendicular axes, with sign on each. Both axes occur in 18 rows, since the nonzero eigenvalues of G are both 18.

This gives two actual missing sign columns c,d: in the first axis use the row sign in both columns; in the second use it in the first and its negative in the second. Their Gram contribution is 2G and the completed square is Hadamard. There is no rational-only or fractional completion in this argument. Write t,u for the missing column sums and make both nonnegative by changing their column signs.

## The integral row identity

Parseval and expansion of the constant vector in the completed square give
```
34s²+t²+u²=36²,
36=s R_i+t c_i+u d_i
```
where R_i is the original row sum. All column sums are even, and |s|≤6. For s=0 the absolute missing sums are 0 and 36. For s=2 their possibilities are (2,34) and (22,26) up to ordering. The latter violates t+u≤36: by orthogonality of the missing columns, the number of rows with both signs negative is (36−t−u)/4. For s=4 there is no pair of even sums (their halved squares would sum to 188). For s=6 the only possibility is (6,6). These claims can be checked by listing the even integers 0 through 36.

Consequently the exact forced biased profiles, with s positive, are
```
s=2:   18 rows with 17 plus, 17 with 18 plus, 1 all-plus row.
s=6:   12 rows with 19 plus, 18 with 20 plus, 6 with 21 plus.
```
The first line follows by taking (t,u)=(2,34); the negative entry in the 34-sum column meets a positive in the other missing column. For s=6,t=u=6, the (++),(+−),(−+),(−−) pattern counts are (12,9,9,6), and R_i=6−c_i−d_i.

## Attainment and a gluing consequence

For s=0 use a normalized Hadamard 36 and drop its all-plus column and any other column. For s=2 start with the same square, negate its all-plus row and then all nonconstant columns, so every nonconstant column has sum two. Drop the formerly constant column and one other.

For s=6 an explicit regular Hadamard of order 36 comes from the 6×6 cyclic Latin square. Its vertex set is the cells (i,j), and two distinct cells are adjacent if they share row, column, or i+j mod 6. Let B_1,B_2,B_3 be the three equality matrices including loops; B_i²=6B_i and B_i B_j=J for i≠j. Thus for A=B_1+B_2+B_3−3I one has A²=9I+6J and A1=15·1. It follows immediately that J−2A is Hadamard and has all row and column sums 6. Drop any two columns. Global sign reversal gives the negative profiles.

In particular, if one wants to glue copies of the two minimum-budget wings *without changing their own contact distributions*, their common column means can match only at zero: the sets {0,±1/28} and {0,±1/18,±1/6} intersect there. Matching that marginal is a necessary condition, not a substitute for the cross-wing orthogonality test. The two missing columns explain why the smaller wing admits a regular bias unavailable to the larger one.

Archive routes: [the Ferrers sign-boundary study](https://github.com/eliottcassidy2000/math/commit/74e0eab7c6545111ee89c36fa0a03450c0b16a6a) motivates completing the missing interface rather than filling it by rank alone; [the 89-prefix two-tiling chart](./shannon_zeckendorf_89_prefix_tournament_smith_and_runner_intervals_20261212.md) supplies the split and common marked rows; [the finite unitary 27-orbit census](https://github.com/eliottcassidy2000/math/commit/6d138cf81b82c644b4c9d05da7ecb01640d25b63) motivates using the complement Gram form to constrain the actual labels.
