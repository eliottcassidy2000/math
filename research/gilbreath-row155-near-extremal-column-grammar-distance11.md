# General four-space column grammar and exact five-lie residue at row155

Continues the [actual 76-read minimum uniform block](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) and [the 3-to-5 square code grammar](https://github.com/eliottcassidy2000/math/blob/08cf01e5d0d14acb12597f4eeb0961eb2cee9f92/research/gilbreath-four-lie-five-circuit-column-grammar.md). The exact cost of five wrong answers (distance11) is **22**. Thus distance 40k+11 costs exactly 76k+22 for every k>=0.

## General near-extremal four-coordinate classification

Let a binary even linear code of dimension four have length L and even minimum distance D, with D<=L<=2D. Write weight(x)=D+2e_x for x in F2^4\{0}; let z be the multiplicity of zero generator columns. Then
    E=sum_(x!=0)e_x = 4(L-z)-15D/2.
For v!=0, Fourier inversion of the weight function yields
    f(v)=2D-L+z+(1/2)sum_(x dot v=1)e_x,     f(0)=z.
Consequently the complete classification in this range is nonnegative z,e_x with the stated mass E and weighted vector XOR zero. Conversely, that formula constructs the exact multiplicities (nonnegative as L<=2D); inverse Fourier or direct counting verifies every stipulated weight. This is the marked overlap grammar including arbitrary *near-extremal* lengths, rather than only the 4m by 2m diagonal.

For distance11 on row155 the two complementary source planes require a linear four-space of distance11. Griesmer gives 11+6+3+2=22. Extend a putative length22 read bank by parity: L=23,D=12, yielding E=2-4z. Thus z=0, E=2 and the only possible pattern is a single doubled nonzero atom x. The code columns are every nonzero vector once, plus a second copy of the eight vectors v with x dot v=1. Up to the named complementary shores, x is either on a shore or across them. Our successful bank uses the cross atom x=5.

Label the two source triangles by coordinate axes 1,2 and4,8. Append the three remaining vertices of the third marked plane through coordinate2, then a wholly disjoint affine quadruple, then six free words. All chosen words are even 23-bit vectors with pair distance at least12, arranged so the four actual source XOR circuits hold. This is a finite constructive extension of the classified local frame. Puncture its first bit. The exact 20 words before puncturing are:
```
0 933660 3353273 1791085 1892986 3447982 8259552 4830363 7456540 3699591 5401814 2805043 2598471 4545079 6746621 6891886 1935829 5413707 8386560 131040
```
and after puncture the actual codewords are
```
0 466830 1676636 895542 946493 1723991 4129776 2415181 3728270 1849795 2700907 1402521 1299235 2272539 3373310 3445943 967914 2706853 4193280 65520
```
Direct count of all 190 distances gives minimum11. The optimal 22-read bank in original packed physical planes 1,2,3 (block [272,360), same convention as previously) is:
```
83000000000010001040000001
200000000000000000000000000000000000000281000001000008000040000002
24000000100001000000000000b
200000000000000000000000000000000000000242000001000018001040000009
12c1000000000018001040000001
200000000000000000000000000000000000001281000000000008000000000009
200000000000000000000000000000000000001242000000000010000000000002
1080000001000008001000000008
20000000000000000000000000000000000000104200000100000800004000000a
200000000000000000000000000000000000001083000001000000001000000001
2000000000000000000000000000000000000002c1000000000008001040000000
200000000000000000000000000000000000000280000000000000000040000008
200000000000000000000000000000000000000240000000000018000000000008
200000000000000000000000000000000000000080000001000008001040000009
83000001000010001000000000
41000001000008000040000000
10c2000000000000001000000003
100200000000001800004000000a
20000000000000000000000000000000000000100300000000000800100000000a
12c1000001000010000000000000
200000000000000000000000000000000000001243000001000010001000000008
1202000001000010000040000002
```
This is an explicit certificate; no heuristic search assumption is required. The 76-read uniform block adds 40 distance, leaving the parity-corrected lower bound sharp in this entire residue.

## The whole-orbit versus cyclic-orbit scale

An additional exact computation on the 20 balanced cut types establishes that if one insists on using every member of a full symmetry orbit with identical multiplicity, the least uniform distance is 9600, with 18,240 reads. Here is one witness in the type order of the earlier [all-lie cut design](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md):
```
0 30 3 6 3 6 3 0 0 7 3 3 1 3 3 15 5 110 30 15
```
Use the type order from enumerating the 15-bit masks in ascending order and inserting each new balanced count type at first appearance, canonicalized by the simultaneous side-swap and complement. For exact minimality: form the matrix of whole-orbit pair-distance contributions, select independent equation rows, and reduce over Q. The equations for multiplicities x7 and x10 are
    96*x7=D-480*x5-960*x9-864*x8,
    200*x10=D-600*x3-1800*x13.
Thus D must be a multiple of lcm(96,200)=2400. Bounded nonnegative integer enumeration of nine free coordinates at D=2400,4800,7200 found none. At 9600 it found the witness above. This was checked independently with the integer optimizer and exact integer row-reduction enumeration. A detailed replay is supplied in the adjacent code file. In contrast the 76-read cyclic-subgroup construction achieves D40, so preserving *all* of the labelled symmetry during the selection costs a factor240. Once individual cut choices are retained, the uniform period is minimal.

The same grammar covers all allowed local height windows; it distinguishes the permanent marked four-space from the surplus code columns. It is a finite conditional language theorem, not an assertion about infinite prime renewal.
