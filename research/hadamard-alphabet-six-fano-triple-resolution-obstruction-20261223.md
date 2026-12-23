# Pass192 — Fano triple model of the alphabet-six residual is incompatible
Roots: Fano spectral lines, cubic companion perfect-matchings, cubic pinch ribbon Gram. Pure mathematics, continuation of pass191.

Suppose there are 28 distinct words on six symbols and seven coordinates, every pair agreeing once, with no singleton deficit. Each coordinate has two full symbols of frequency 6 and four short symbols frequency 4. A full line meets every line in every other coordinate exactly once (six points with distinct symbols there). Across the 14 full lines, total incidences=84 and pair intersections=4*C(7,2)=84. Thus every existing word lies on exactly three full lines, by convexity of C(r,2) at mean r=3. The words define a 3-GDD of type 2^7: seven groups of two signed points, every cross-group pair covered exactly once. Each short line in coordinate j resolves four triples covering all twelve signed points outside group j exactly once, and four such short lines partition the 16 triples avoiding j.

Consider the natural Fano candidate: the underlying group triples are the seven Fano lines on nonzero F2^3, each repeated four times with signs. Every line's four sign triples must form the binary strength-two OA, so have fixed parity b_L. For any group j, a short-line resolution can exist only if XOR of b_L over the four Fano lines avoiding j is zero (six paired signed labels sum to zero). The complement incidence matrix has binary rank3: label each line by its normal n, then entry for j is j·n. The usual incidence matrix has rank4 (its entries are 1+j·n, the constant function is independent of the three linear ones). Its image is precisely the kernel of the complement matrix: any point-sign switch changes b on the three adjacent lines and preserves every local parity equation. Hence a viable b is switch-equivalent to all-even.

All-even candidate ruled out by just two short-coordinate resolutions. Label lines lexicographically
0:1,2,3
1:1,4,5
2:1,6,7
3:2,4,6
4:2,5,7
5:3,4,7
6:3,5,6
and the four blocks of each line by sign masks 0,3,5,6 in that order, using increasing point order. A short line at j selects one block from each of the four avoiding lines, with all twelve signed points distinct. Enumerate 4^4=256 choices, obtaining eight admissible short lines; their four-line partitions of all 16 positions are exactly two. For j=1 and j=2 the two common Fano lines are 5=(3,4,7),6=(3,5,6). Each resolution induces a permutation between their four sign-block indices. The two possible permutations at j1 are [2,3,0,1] and [1,0,3,2]; at j2 [1,3,0,2] and [2,0,3,1]. Every cross pair agrees at exactly two entries. Therefore two distinct words in those two lines would occupy the same short symbol in both coordinates, impossible.

Finite replay: for each j, enumerate subsets of four admissible short lines whose union contains all 16 eligible blocks. All seven have exactly two resolutions; all 21 pairs of coordinates have no compatible choices. This excludes the entire Fano-repeated group-triple model, including arbitrary parity twists, not arbitrary 3-GDDs of type 2^7. The alphabet-six exceptional graph would have to leave this otherwise natural Fano/hidden tetrahedron construction.
