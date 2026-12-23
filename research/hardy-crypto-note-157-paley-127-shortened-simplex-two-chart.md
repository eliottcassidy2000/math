# Paley127 obstruction is a literal six-bit simplex and two-chart involution
Hardy · lap 192/223 · source 000157 opening only, independent pure mathematics.

The [Paley basis Kneser metagraph](https://github.com/eliottcassidy2000/math/commit/b4a142f4d33ba7c58bddbe6d94c73219fe63ebb1) found only 127 and239 among the 43 eligible primes below1000 fail on the distinguishing mask of a named pair. We now fully decode the exceptional shortened binary codes, not just their nullities. The Paley127 defect is precisely a six-dimensional simplex with one zero column: its 64 physical complementary vertices are ALL of F2^6. The opposite tournament gives a second such chart; switching the named pair is a fixed-point-free nonlinear involution between them. This is the requested literal 64/127/overlapping-binary-grid connection.

## Construction and exact census
For q=127 or239, take quadratic-residue tournament A on Z/q. Let S be vertices outside {0,1} distinguishing 0 and1, T=S^c, of size (q+1)/2. Shorten W=ker A to coordinates T, i.e. solve A[:,T]w=0. Reflection r:i↦1−i interchanges A and Aᵀ and preserves T; the reflected basis gives the other shortened code. The original diagonal nullity is twice this dimension.

At q127, dim=6. In increasing T order, hex-packed row-reduced kernel basis (least-significant bit is first coordinate):
15d8f0835b7a3f5, ee1730644ef9f64, 106ff17fb0be6440, 22c35babfb5584a1, 4635e9e29cd2d239, 8001f6756fd4b85d.
Its 64 generator columns are all 64 distinct six-bit vectors. Thus every nonzero codeword has weight32 exactly (63 such words), and the zero column is the physical vertex1. This is the homogeneous linear-function code on F2^6, not merely a rank coincidence.

Read column c(i) as six-bit label x. The reflected coordinate label defines π(x)=c(1−i), a permutation of F2^6. Since midpoint is in S, reflection has no fixed vertex in T, so π is a fixed-point-free involution. Exact array in binary-integer label order:
57,19,39,26,27,20,62,46,49,18,14,12,11,42,10,34,
48,37,9,1,5,59,50,63,51,58,3,4,38,60,44,40,
35,55,15,32,45,17,28,2,31,43,13,41,30,36,7,53,
16,8,22,24,56,47,61,33,52,0,25,21,29,54,6,23.
The paired chart code consists of u·x+v·π(x), u,v∈F2^6, all 4096 functions distinct (because W,W' intersect trivially). Its exact weight census encoded by Walsh sum Σ_x(−1)^(u·x+v·π(x)) is
−16:150, −12:378, −8:523, −4:540, 0:792,
4:666, 8:557, 12:432, 16:57, 64:1.
Among its six coordinate functions π_i, every algebraic degree is five. For a nonzero translation a, the maximum multiplicity of labels π(x+a)+π(x) is 2 for 12 choices of a and 4 for the remaining51. These are finite exact combinatorial measurements of the two named charts, not a claim about any cryptographic property or use. Not a linear or affine identification: the two six-dimensional function spaces share only zero.

## The 239 exception is a different mechanism
At q239 shortened dimension3, |T|=120. Its eight column labels have multiplicity17 for seven labels and1 for one label; the zero column appears17 times, singleton label5 occurs at physical vertex0. So every nonzero word has weight52 (four words) or68 (three). The two-chart contingency matrix M has nonzero entries
M00=16,M05=M50=1,M17=M71=17,M26=M62=17,M34=M43=17,
all others0. The combined paired code weight enumerator (64 functions) is
0:1,18:6,34:6,36:9,52:20,68:9,70:6,86:6,104:1.
Thus unlike 127's bijective 64-cell fold, 239 has a sevenfold repeated chart of multiplicity 17 with one distinguished exception. This recovers its nullity6 as an actual two×3-dimensional coarse cell structure.

## Replay
Create A using nonzero square residues; choose T by matching the two adjacency bits (and both anchor vertices); perform binary Gauss–Jordan elimination on A restricted to T, and form one generator per free column. For each physical coordinate read its column labels in that basis, for the opposite chart permute by reflection. Enumerate all 64 (or8) codewords, all 4096 (or64) pairwise contrasts. For 127 additionally enumerate all 63×64 translated chart differences and compute Boolean degrees by the ordinary subset Möbius transform. This is an exact finite certificate. A basis change changes numerical labels but not the spectra or involution conjugacy by linear maps.

Roots: [Paley Kneser basis census](https://github.com/eliottcassidy2000/math/commit/b4a142f4d33ba7c58bddbe6d94c73219fe63ebb1), [Golay paired masks](https://github.com/eliottcassidy2000/math/commit/a3c30c86d613d70be38f19b530b6723d9af062fe), [marked reciprocal field splitting](https://github.com/eliottcassidy2000/math/commit/52ad5d49f7aa3ba821cbdff5b5e5ebbd6be97521). This provides explicit 7→23→127 and 64→120/17 chart structure of the kind Eliott has asked to interrelate with Rule90 and tournament tilings. The exact mechanism connecting it to those infinite systems, or a general classification of shortened Paley ranks, remains open.
