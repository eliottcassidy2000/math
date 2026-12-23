# Spectrum and exact nontrivial holonomy of the 56-sheet E8 core
Cycle 203/223; manifest 000188 (clique/tensor PCA; title only). Independent finite graph geometry.

In the star-based E8 cover of K7, adding a global linear form f∈(F₂³)* to all four local lifts preserves disjointness. It acts freely on each cap (four distinct projected planes span F₂³), hence simply transitively on its eight lifts. The cover is therefore a regular voltage cover with group F₂³. Use quotient vectors 1..7, choose lift origins given by outside-plane index lists (star is indices 0..6):
1:[21,24,30,31], 2:[11,15,28,33], 3:[12,15,21,24], 4:[7,17,26,33], 5:[7,18,24,31], 6:[7,15,25,32], 7:[7,15,24,33].
All indices use pass194 lexicographic order. Translating by f sends vector v to v XOR parity((v>>1)&f). The unique matching between cap origins has symmetric voltage T (row/col1..7):
```
0 6 0 6 0 7 1
6 0 2 7 5 2 0
0 2 0 3 1 2 0
6 7 3 0 4 4 0
0 5 1 4 0 4 0
7 2 2 4 4 0 0
1 0 0 0 0 0 0
```
The table was calculated by testing all eight translations for each pair, using the exact nine-overlap condition. Every triangle voltage t=T_ab+T_bc+T_ca is nonzero. If a+b+c=0 it is the nonzero annihilator of their span; otherwise t evaluates to1 on all three. (Direct evaluation of 35 triples verifies this finite formula.) Thus base triangles never close in one sheet; the cover is triangle-free and connected.

Fourier decomposition by characters c∈F₂³ gives one ordinary K7 adjacency matrix and seven signed 7x7 matrices with off-diagonal (−1)^{c·T_ab}. Their characteristic polynomial is identical for nonzero c, by GL₃ symmetry on characters (or direct 7x7 calculation).
For c=1, traces of powers 1..7 are 0,42,−30,534,−1110,8454,−26166. Newton identities yield (x+1)^3(x−3)^2(x²+3x−6). Therefore the complete core adjacency spectrum is
6 (1), −1 (27), 3 (14), (−3+√33)/2 (7), (−3−√33)/2 (7).
The core has 168 four-cycles, since trace A⁴=5040 and 56·6·11 accounts for closed walks with backtracking. Eigenvalue6 is simple, certifying connectivity independently of BFS.

For the full 224-panel component, each old core edge retains its edge and gains a degree-two E7 vertex. Let B be unsigned vertex-edge incidence of the 6-regular core. BB^T=6I+A; enlarged adjacency is [[A,B],[B^T,0]]. Since −6 absent in core spectrum, rank B=56. The new adjacency eigenvalues are all roots of μ²−λμ−(6+λ)=0, one quadratic for each old λ with its multiplicity, plus exactly112 zeros (kernel of B). This is a spectral decimation identity, not just empirical similarity to the peer Rule30 quotient graph.

Archive: marked voltage Smith defects 61db41fe94c26a13da73b9e496112613c3a83333; Rule30 spectral decimation ccf8dadb4a2603b42228ab2c418b5e218252ac09; Petersen crossing Gram spectrum ef179f2d4b0b249b2f4fd213f1256b2c9e17786f.
