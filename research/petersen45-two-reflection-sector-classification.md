# The 45-coordinate rational match fails for two independent reflections

This refines the [joint-reflection match and integral defect](https://github.com/eliottcassidy2000/math/blob/e56d72a2a717b2edc99e603239b244f1323df6c1/research/ramanujan_wheel_45_signed_integral_lattice_cuspidal_rail.md). On the CRT suffix A_7 tensor A_11, the two separate reflections have traces -9 and -5, and their product has trace +1. Indeed the sign-rank sectors ordered (++,+-,-+,--) are (8,10,12,15). On the 45 oriented edges of KG(6,2), the nontrivial involutions of S6 act with traces 9,1,-3 for one, two or three transpositions. So a double transposition models the **joint** reflection over Q, but no involution models the 11-reflection: its trace has magnitude 5. A global character twist can change a sign, not its magnitude. Hence no equivariant comparison with both signs, even over Q, can come from relabeling the six switch symbols or from a global twist of that relabeling.

## Complete signed and integral four-sector census

For each faithful Klein-four subgroup of S6, encode its three nonidentity types by their transposition counts. The table gives the four rational ranks in sorted order and the quotient by the sum of the four integral eigensublattices:
```
types   ranks           multiplicities of (Z/2, Z/4)
112     7,11,11,16      21,7
123     8,10,13,14      20,8
222     11,11,11,12     21,9
233     10,11,11,13     21,7
CRT     8,10,12,15      22,8
```
The nearest type 123 matches the number of quarter-denominator defects but still misses two binary defects and has different rational sectors.

Replay without any lattice reduction: enumerate permutations of six symbols, retain the 75 nonidentity involutions, and take each pair of distinct commuting involutions a,b. (There are 15 transpositions, 45 double transpositions, and 15 triple transpositions.) On the 45 unordered switch edges, read the orbit of e as {e,a e,b e,ab e}. The numbers of size-1,2,4 orbits for the four types are respectively (3,7,7), (5,4,8), (3,3,9), (3,7,7). At a fixed edge count +1 if its orientation is preserved and -1 if reversed. The four ranks are the Fourier transform of the identity trace 45 and the three involution traces, divided by 4. On an orbit of size 1 the splitting index is one, on size 2 it gives one order-two factor, and on size 4 it gives two order-two factors and one order-four factor, because the full Walsh matrix has Smith diagonal (1,2,2,4). For size 2 a stabilizer sign merely shifts the allowed characters; it has the same two-point Smith diagonal (1,2). Thus orientation is fully accounted for in the rational rank calculation and does not change the orbit-wise defect count.

This compares the suffix's given local sign operators with those physically provided by six-label switch relabeling. It does not rule out installing a nonpermutation action on an unrelated abstract 45-space, or say anything about the actual primes.
