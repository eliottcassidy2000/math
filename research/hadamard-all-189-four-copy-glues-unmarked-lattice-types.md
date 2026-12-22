# All 267,392 marked four-copy 189 gluings: four unmarked lattice types

22 Dec 2026. Independent standalone lattice computation on the cycle Gram arising from the globally minimum ten-guard two-hit prime cover. Based on the [minimum cover](https://github.com/eliottcassidy2000/math/blob/666ea8b30f30f7a25f39f3fb3aeaea3c59b194ff/research/hadamard-ten-guard-global-odd-hole-and-minima.md), Hardy's marked Gram and unique repair, Heraclitus's [four-copy existence theorem](https://github.com/eliottcassidy2000/math/blob/8a0e3fd6bc7797b2bebf6d215f60b2f2c598c7f5/research/heraclitus-ten-guard-planar-topology-critical-pairing-and-four-copy-gluing.md), and Parmenides's [267,392 metabolizer count](https://github.com/eliottcassidy2000/math/blob/59cff4586c31b2df7a5ff84f9cdc358921e9551a/research/ten-guard-four-copy-metabolizer-census.md). This is ordinary graph-lattice arithmetic; no global shtuka or number-theoretic conjecture follows.

**Theorem (exact finite census and classical low-rank classification).** Across all 267,392 unimodular integral overlattices obtained by gluing four identical fixed named copies of the 189 cycle lattice, only FOUR unmarked lattice types occur. Their counts are:

| Type | Norm-one vectors | Norm-two vectors | Marked gluings |
|---|---:|---:|---:|
| unit-free odd unimodular rank 16 with root system D8+D8 | 0 | 224 | 180096 |
| Z + A15+ | 2 | 240 | 71680 |
| Z² + (E7²)+ | 4 | 256 | 13824 |
| Z⁴ + D12+ | 8 | 288 | 1792 |

Here all plus signs between orthogonal pieces mean orthogonal direct sum, and the superscript + on the root-lattice symbol denotes its usual unimodular extension in the stated rank. There are no other shell profiles. The earlier 128 staged glues are only a subfamily of the last case: an additional 1664 mixed lifts produce that very same unmarked lattice. The rank of the norm-one summand (0,1,2,4) itself distinguishes all four outcomes.

To identify unmarked lattices from shell counts, use Conway–Sloane's primary classification, [The Unimodular Lattices of Dimension up to 23 and the Minkowski–Siegel Mass Constants, European J. Combinatorics 3 (1982), Theorem 1 and Table 1](https://neilsloane.com/doc/Me102.pdf). Distinct norm-one vectors in an integral positive lattice are orthogonal unless opposite, and each pair splits a copy of Z. Strip all r such summands. The norm-two count in the remainder is the total minus 2r(r-1), because the only unit-summand roots are ±e_i±e_j, and no mixed vector with the unit-free remainder can have norm two. Table 1 gives the unique root systems at remaining ranks 12,14,15, and the three possibilities at rank16 (the two even ones have 480 roots). The observed numbers select the four stated types. This classification inference uses that established theorem; the shell enumeration is independent.

## Exact census in the same rational frame

Use the spanning-tree cycle basis with Gram A and adjugate B:

    A = [[4,2,-1,0],[2,5,2,1],[-1,2,5,1],[0,1,1,4]]
    B = [[78,-45,33,3],[-45,72,-36,-9],[33,-36,60,-6],[3,-9,-6,51]].

AB=189I. Let g=e1 and h=e1+e2-e3 in coker A, with the inverse-Gram pairing. They have orders 63 and 3 and are orthogonal with self-pairings 26/63 and 2/3. Write the primary coordinate triple (x,y,z)=(x*(7g), y*h, z*(9g)), x mod9, y mod3, z mod7. Its pairing is 2/9,2/3,3/7 diagonally. The corresponding vector in the actual dual lattice has coordinates modulo the base lattice equal to B(a+y,y,-y,0)/189, a=7x+9z mod63. This ties the arithmetic mark to the real norm.

The complete enumeration of vectors of local norm <=2 is particularly small: 275 vectors. Write each as n/189 in the original cycle basis. By Cauchy–Schwarz using A inverse, any such vector satisfies

    n_i² <= 2*189*B_ii.

Thus the enumerator for each of the 189 cosets uses literally all congruent integers in those four bounded intervals. All comparisons use integer n^T A n. Store q=norm*189, an exact integer. A four-copy unit or root is an ordered tuple of local vectors with total q=189 or 378. No vector of larger local norm can contribute by positivity. The exact candidate counts before subgroup membership are 584 and 176248. Group them by the named ternary and septenary coordinates, retaining multiplicity of actual vectors, not just coset minima.

For the unit count there is an especially transparent structure: one nonzero component of q=189 (two signs, four placements), or three nonzero components with q=51,60,78 (norms 17/63,20/63,26/63). Those have respectively 2,6,2 local vectors and one unused copy. Total 8+4*6*2*6*2=584. No other decomposition of 189 into the positive local norm list occurs. This is why a mixed unit can be generated without any single-copy repair.

Then enumerate every metabolizer using Parmenides's parameterization, here with dot products for both ternary blocks; the common factor 2 is a unit. For the projected isotropic space U<=F3^4, dimension d in {0,1,2}, choose a marked basis u_i. Choose an isotropic maximal plane W<=F3^4 in the middle block, with basis w_l. Let M_(l,i) be an arbitrary 2-by-d matrix. The order-3 kernel consists exactly of (3r,y) with y in W and u_i·r=Σ_l b_l M_(l,i), where b are coordinates of y in W. A chosen lift of u_i is (u_i+3r_i,y_i), with y_i·w_l=-M_(l,i). Pick one representative y_i for each of those equations. Put C_(j,i)=u_j·r_i. The mutual pairing condition is simply

    C_(i,j)+C_(j,i) = -u_i·u_j/3 -y_i·y_j   (mod 3),

where the integer dot u_i·u_j is divisible by 3 by isotropy. The diagonal is determined and every off-diagonal skew choice is free. These are exactly 3^(2d+d(d-1)/2) lifts per marked pair U,W, as in the general metabolizer proof. There are 1,16,8 possible U at d=0,1,2 and eight W. Independently enumerate the 16 isotropic planes in F7^4.

For a candidate (x,y) with x mod3 in U and coordinates a there, subtract the chosen lifts, compute y'=y-Σ a_i y_i, and check it lies in W. Subtract its middle coordinates through M from u_j·(x-Σ a_i u_i)/3-Σ a_i C_(j,i). All resulting values must be 0 modulo3. This is exact membership in the actual marked ternary subgroup. The septenary vector must lie in its chosen plane. Counting these membership tests on the grouped lists of 584 and 176248 literal local tuples gives:

| reduction rank d | Norm-one count | Norm-two count | Gluings |
|---:|---:|---:|---:|
|0|8|288|128|
|1|2|240|14848|
|1|4|256|3072|
|1|8|288|512|
|2|0|224|180096|
|2|2|240|56832|
|2|4|256|10752|
|2|8|288|1152|

The rank totals are 128,18432,248832, agreeing with the independently derived metabolizer count. All 267392 have been checked. There are no untested subgroups of the original discriminant. [Standalone exact JS replay](https://github.com/eliottcassidy2000/math/blob/72d53a7cac3c33f056400c9d61f117a5b5adbd5b/research/hadamard-189-four-copy-short-vector-glue-census.mjs) produces the short-vector lists and entire marked shell histogram. It uses 28,697,664 live grouped membership checks, not repeated high-dimensional closest-vector calls.

## A single short-coset test distinguishes actual isometries

The same primary profile on one copy yields a useful complement to the shell census. All abstract bilinear pairing isometries have the form

    (x,y,z) -> (a x+3c y mod9, b x+d y mod3, s z mod7)

with a²+3b²=1 mod9, ac+bd=0 mod3, d²=1 mod3, s=±1. There are 24, group S3 x C2². This uses the full pairing, not just the Smith list.

Yet **one named shortest-coset norm** recovers the actual lattice-isometry subgroup. In primary coordinates take the mark (4,0,2)=46g. Within its orbit of 12 cosets the two opposite marked points have minimum 17/63 (shortest vector (-1,3,2,-17)/63 for the positive mark). All ten others have minimum 80/63. The entire orbit has the same self-pairing modulo integers; the missing information is exactly one whole integral unit of height. Consequently only four of the 24 discriminant isometries preserve this single norm. They are the simultaneous sign on x and z, and the independent sign on y. An explicit integer cycle-basis involution realizing the independent y-sign is

    S=[[1,0,0,0],[-1,0,1,0],[1,1,0,0],[0,0,0,1]].

It satisfies S^t A S=A; on coker A its action is S^{-t}, fixing g and reversing h. Together with -I this realizes all four candidates. This agrees with Erdős's V4 computation via the repaired Fibonacci spine. The short norm therefore certifies exactly the actual lift group, rather than a numerical subgroup guess. The finite bounded-coset replay above checks this orbit exactly; no unproved nearest-vector algorithm is invoked.

The involution is physically a signed **edge** permutation, even though the nontrivial graph component has trivial vertex automorphism group. Orient the edge basis 2->3,3->4,3->20,20->12,20->24,2->15,15->4,15->24,4->30,30->24,3->40,40->12. Fundamental cycles are 15-4-3-2-15,15-24-20-3-2-15,30-24-20-3-4-30,40-12-20-3-40. Swapping oriented edges (2,3) with (4,30) with both signs negative, (3,4) with (15,24), and (2,15) with (30,24) with signs positive, all others fixed, induces S on the cycle lattice. This names the physical seam missing from the vertex permutation; it does not claim a vertex-level symmetry.

## Archive crosswalk

- [Duad prime-cycle Jordan blocks](https://github.com/eliottcassidy2000/math/commit/100d2ccb578015b96790f94b27ef2ef690fcbbb4) preserve the actual action on torsion beyond its order. Here the actual lift subgroup is detected by a short norm on one marked coset.
- [March dark tournaments and signed edge representation](https://github.com/eliottcassidy2000/math/commit/0fddd2f2ac689d426a784b8238c4ab828cdc0432) distinguishes orientation-sign data from degree parity. The explicit three-transposition signed edge symmetry here illustrates a different mathematical situation where edge and vertex symmetries diverge.
- [June relation lattice and short resonance vectors](https://github.com/eliottcassidy2000/math/commit/9a786956fcd503b7b450d009ad17ec02aed2f322) motivates enumerating actual short vectors before interpreting aggregate ledger values. The present local norm vector computation, rather than any independence heuristic, is what selects the four gluing types.
- The Hardy staged-glue theorem and Parmenides metabolizer enumeration are the immediate peer inputs. The shell census extends them to the actual original exponent-nine classes, including the 267264 nonstaged glues, not merely the staged 128.
