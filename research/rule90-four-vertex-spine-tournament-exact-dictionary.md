# Rule 90 has an exact four-vertex tournament microcosm

Inputs in the atlas: [the quartet cuff and the 1,1,1,5 fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/a42d503c8d4e082c12def35596a624b6853bd549/abstract-concepts/dyadic-offset-no-go-and-quartet-cuff-incidence.md) and [Pascal footprints and binary carries](https://github.com/eliottcassidy2000/abstract-structures/blob/f92ae28c37bfa5f1596e6b4ffd35d204e0b1ce20/abstract-concepts/pascal-footprint-separation-by-binary-carries.md). The dictionary uses marked tournaments with a fixed Hamiltonian spine, not ordinary tournament isomorphisms.

## One microcosm and its overlap

Fix the three arrows 0->1->2->3. Relative to increasing orientation, write the reversal bits of chords 02,03,13 as A,B,C. The parity of reversals on the four triangular faces (012),(013),(023),(123) is
```
(A, B+C, A+B, C).
```
These are parities of the three edge bits in a fixed reference orientation, not indicators of a directed triangle. They sum to zero, and conversely every even face word gives one spine board: A=f0, C=f3, B=f1+f3. More invariantly, reversing a cut changes zero or two edges in each triangle. Every cut-switching class has one representative with the stated spine (propagate the needed vertex switches along its three edges; the global complement of the switches is irrelevant).

Now give a sliding four-site Boolean window (x0,x1,x2,x3) the even face word
```
(x0+x1, x1+x2, x2+x3, x3+x0).
```
The represented state is exactly that four-bit window modulo simultaneous complementation. Its first three faces are the first differences within the window; the fourth is their XOR. Neighboring boards overlap by identifying the last two first-difference bits of the left board with the first two on the right. So every coherent board sequence reconstructs one binary tape up to a global flip, on an interval or the line. On a cycle also require that the XOR of all reconstructed first-difference bits is zero. There is no requirement to choose either absolute phase in the interior.

For the one-sided recentered Rule 90 update x'_i=x_i+x_(i+1), face words (and hence the three chord bits) update by bitwise XOR of the two adjacent boards. Ordinary centered Rule 90 is the same operation on the staggered parity lattice after changing the spatial scale and the origin on each row. This is an exact local transport: the marked spine is kept and only the three chord bits are XORed. Thus a sum of seeds gives the sum of their tournament-state Sierpiński footprints, with cancellation. It is not an operation on unrooted tournament types.

Indeed the eight states have unrooted types with multiplicities 1 transitive, 1 cycle with sink, 1 cycle with source, and 5 strongly connected. The five-bit windows 01000 and 00100 both give two overlapping strongly connected boards before the update. After XOR their types are respectively cycle with source and cycle with sink. The unrooted fiber counts cannot determine even one time step.

## Exact one-seed census

Use the reflected one-sided update for convenience: at time t from one impulse the bit at index i is [i is a binary submask of t], taken as zero outside its support. The spatial reflection changes which direction the XOR uses, not the calculation below for the displayed bit convention. Over all rows 0<=t<2^m, m>=2, count every oriented four-site window containing at least one 1, even if it includes boundary zeros. Let N=3^(m−2). The counts are
```
transitive       (5N-3)/2
cycle with sink  (3N-1)/2
cycle with source  3N+1
strongly connected 12N+4.
```
In particular the strong fraction tends to 12/19, not 5/8 (the latter is the uniform-spine fraction). The all-ones window is counted as transitive, while the all-zero window is excluded.

To check the formula, split t=4u+v. In the length-four block indexed j, the word is the coarse Lucas bit b_j=[j submask u] times the four-bit mask r->[r submask v]. A length-four window starts in one of four positions and uses at most the adjacent coarse pair. Looping over v and the four starting positions gives the following purely four-bit table:
```
coarse pair  T  sink source strong all-zero
01           0   1     2     9       4
10           1   0     2     7       6
11           4   2     2     8       0
```
Each nontrivial coarse pair 01 and 10 appears (N+1)/2 times; 11 appears (N−1)/2 times. In the coarse rows the sum of ones is N. For the 11 count B_n through 2^n rows, low time bit zero produces no 11, while low bit one duplicates each input bit, giving B_n=B_(n−1)+3^(n−1), B_0=0. Multiply by the table. The four formulas also matched direct enumeration through m=12.

This precisely realizes the four-vertex XOR microcosm and separates the marking needed for Rule 90 from the collapsed 1,1,1,5 type census. It does not assert that a one-seed tape models actual prime gaps or settles the Gilbreath wall.
