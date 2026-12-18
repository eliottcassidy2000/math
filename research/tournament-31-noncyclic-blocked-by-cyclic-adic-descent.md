# Cyclic 3-adic failures also exclude noncyclic Steiner completions

For a translation-invariant triangle reserve on Z/31, write A for the distance-incidence matrix of its legal triangle orbits, and b for the all-ones distance vector. Suppose a Steiner sheet fits the reserve, not necessarily cyclic. A triangle having a repeated undirected distance may occur in such a sheet, so legal-only signed tests cannot directly exclude it. However, if the sheet uses only legal triangles, then it is already excluded by each cyclic signed 3-adic failure in the [2232-layout census](https://github.com/eliottcassidy2000/math/blob/b1408871de3163eeda94beb9a4ec0f8a9a2dbb19/research/tournament-31-maximal-remainders-signed-and-3adic-cover-census.md).

Indeed let x_O count the actual triangles of the putative sheet in orbit O. The sheet uses each of the 31 pairs at a given undirected distance exactly once, so A x=31 b. This is just translation averaging without division. Since 31 is a unit modulo 3,9 and 27, a solution at scale 31 would give a solution of A y=b at every such precision. Moreover 3b belongs to the signed legal-orbit lattice (use all residual legal orbits), so Bezout implies 31b belongs if and only if b belongs. In particular 1782 of the 2232 signature layouts, including the named one, necessarily need at least one nonlegal (arithmetic progression) triangle in **any** noncyclic extension.

## Stronger forced progression count on the named reserve

The [named three-clock reserve](https://github.com/eliottcassidy2000/math/blob/ca4f175d235f3190b790b84118c061d26838e297/research/tournament-31-residual-parity-triple-clock-obstruction.md) has legal types XXY, YYZ, ZZX. An arithmetic progression has all three distances in one doubling cycle, and hence adds type XXX, YYY, or ZZZ. Let U,V,W be the actual counts of legal triangles of each type and P_X,P_Y,P_Z the counts of progressions in the corresponding cycles. An arbitrary Steiner sheet in the reserve, if it exists, must satisfy

    2U+W+3P_X = U+2V+3P_Y = V+2W+3P_Z = 155.

Over the integers the first equality implies W−V ≡2(U−V) mod 3, etc.; more usefully, eliminating V,W gives

    9U = 465−12P_X+6P_Y−3P_Z.

Dividing by three and reducing mod 3 yields

    P_X+P_Y+P_Z ≡ 2 (mod 3).

Thus at least **two** progression triangles are mandatory for any further Steiner sheet in this named reserve. The calculation applies to individual triangles: their 31 translates need not be included. It does not eliminate completions that use progressions and makes no claim that a sheet with two progressions exists. The transferable principle is that coprime orbit averaging preserves the low-prime obstruction, but only when the physically available orbit types are all retained in the ledger.
