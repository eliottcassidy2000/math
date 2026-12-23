# The rough cube's cofactor board is a rank-two translation invariant, with nonintegral missing diagonals

Apply the [four-center cofactor law](https://github.com/eliottcassidy2000/math/commit/51e3c1681f4fd965d8ba37dffbc850ed9e976324) to Parmenides' [actual 12-prime cube trade](https://github.com/eliottcassidy2000/abstract-structures/blob/cce671dc6a8d6615243fc4f36db2fc34cc784d9b/frontier/andrica-actual-rough-triprime-cube-trade.md). Its factors are n+o_ij with n=100000000000011 and offsets

```
    -  -3508   -214   3722
 -970      -   2552  -1582
 1658    482      -  -2140
 -688   3026  -2338      -
```

All row and column offset sums are zero. For any translated additive magic board of triples (not necessarily this numerical one), row polynomials are r_i(X)=X³+s_i X+t_i, columns c_j(X)=X³+s'_j X+t'_j. Whenever row and column share a factor X+o_ij, their difference is a polynomial multiple of this factor and has degree≤1. Therefore

d_ij=(r_i(X)−c_j(X))/(X+o_ij)=s_i−s'_j

is an exact **translation invariant**, not just approximately stable for large X. The small cofactor matrix is the restriction of a completed additive matrix D*_ij=s_i−s'_j of rank at most TWO; the missing diagonal has a uniquely prescribed cofactor difference even when it lacks a genuine factor. The identity continues to hold for common nonzero offset sum (both cubic and quadratic leading terms still cancel).

For the published board, the row s vector is (−13102572,−4978164,−3780444,−7548132), the column vector (−2081604,−10847532,−6012372,−10467804). Explicit complete cofactor matrix:

```
-11020968 -2255040 -7090200 -2634768
 -2896560  5869368  1034208  5489640
 -1698840  7067088  2231928  6687360
 -5466528  3299400 -1535760  2919672
```

Off-diagonal entries are the actual exact quotients. Row and column products (omit diagonal) give common complementary α=−69026121764948275200, independent of translation. All four β identities agree exactly with
69026121764971053820138420916249585464961880107397117911961600
at the displayed n. Integer arithmetic checked all twelve divisibilities, four pair sums and four β identities.

The forced *formal diagonal* factor, if one tried to fill the missing cells while preserving the additive cofactor law and the existing row/column product marks, would be X+e_i, where e_i=(t_i−t'_i)/(s_i−s'_i). For this board the reduced offsets are

−1116182/7289, 41817946/27173, −13828894/10333, −5114618/1931.

None integer. Thus the cofactor matrix can be completed as an additive rank-two matrix, but **no integer factor diagonal** realizes that rank completion while retaining the product marks and their additive cofactor formula. The obstruction is exact and survives every integer common translation. This is not a statement about arbitrary completions that change the marks or cofactor rule.

The first two denominators factor 7289=37·197 and 27173=29·937. The occurrence of 937 is a numerical echo of Shannon's genuine cubic-coset Kummer exception at order937, not a proven connection between those phenomena. Here it arises from rational missing-center completion. The rank-two law itself is structural and applies to every additive translated triple board, including Riemann's corrected rank-two three-row example.

Roots: prior eight-tiling square/triangular overlap, Witt wild three-center Smith, and absolute-shtuka named primitive remainder pivots. Parmenides' genuine cube supplies the missing actual-prime example; this computation extracts the extra cofactor and integrality information. No prime-free interval or Andrica counterexample is claimed.
