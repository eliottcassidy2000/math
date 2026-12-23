# Quartic carrier cells are a marked A7 inside E8

The [explicit quartic elliptic pencil has Mordell–Weil lattice E8](nemenyi-quartic-pencil-e8-mordell-weil.md). Its 16 factor cells are naturally indexed by pairs across the four row and four column dual basepoints. Interpret each (i,j) as the rational section given by the primal plane line through those two basepoints (the O basepoint is separate).

Use the eight exceptional sections P_1,...,P_8 as a coordinate basis with Gram G=I+J. The full E8 lattice is Z^8 plus the two translates with all coordinates congruent to ±1/3 mod Z. For a pair i,j, its line section L_ij has coordinate vector with −2/3 at i,j and 1/3 at the other six. Its norm is two. Directly,
[
\langle L_{ij},L_{kl}\rangle=|\{i,j\}\cap\{k,l\}|.
]
For the four-by-four cross pairs this is exactly the Gram matrix of the 16 unsigned edges of K4,4. Reversing the sign on the four column vertex coordinates turns unsigned incidence into oriented incidence, so their span is isometric to the root lattice A7 (connected graph edges generate the full coordinate-sum-zero lattice in Z^8).

The orthogonal direction in E8 is W=P_1+...+P_4−P_5−...−P_8. Indeed its pairing with all cross pairs is zero, and its norm is eight. It is primitive because coordinates of every E8 vector are all in Z, Z+1/3 or Z−1/3, and W/k cannot satisfy that common congruence for k>1. The orthogonal lattice has determinant eight by unimodularity and primitivity; since the marked A7 has determinant eight, they coincide. This is a genuine hidden eighth axis beyond the 16 cross-cell directions.

## Exact root grading

Every E8 root may be enumerated in these coordinates. In the integer coset, norm squared is Σv_i²+(Σv_i)²=2, and the roots are ±e_i (16) and e_i−e_j (56). In the +1/3 coset, all entries must be 1/3 or −2/3: an entry of absolute value ≥4/3 already exceeds norm two once the other seven minimum squares are included. If k coordinates are −2/3, squared norm is k²−5k+8, so k=2 or 3. There are 28+56=84 roots, and the negative coset contributes another 84. Total 240.

The shore height h=⟨v,W⟩ equals sum of first four coordinates minus sum of last four. Enumerate:
- Integer ±e_i: eight roots each at h=±1. Integer differences: 24 at h=0 and sixteen each at h=±2.
- Positive fractional k=2: selecting a negatives on the first shore gives h=2−2a and multiplicity binom(4,a)binom(4,2−a), hence 6,16,6 at −2,0,2. The opposite coset doubles these.
- Positive fractional k=3: h=3−2a, multiplicities 4,24,24,4 at −3,−1,1,3, doubled by the negative coset.

Thus the exact root-height law is
[
\begin{array}{c|rrrrrrr}
h&-3&-2&-1&0&1&2&3\\
N_h&8&28&56&56&56&28&8
\end{array}
]
and h=0 is precisely the 56-root A7 subsystem. It is generated already by the marked 16 positive cells: their negatives and differences across a shared row or column give the remaining roots (32 cross plus 24 within-shore roots). The factor-pair labels have not been discarded in passing to the abstract lattice.

Three archive roots: [March n=9 directed disjoint-cycle trace](https://github.com/eliottcassidy2000/math/commit/a4c8fad0be1d9fa087509a75344a38adb6f8d526), [blue-line bipartite skeleton](https://github.com/eliottcassidy2000/math/commit/79cefee98909e6fb6cda10519d9aaf8c87feb252), [21/64 PSD tiling transfer](https://github.com/eliottcassidy2000/math/commit/4b3319421dba45bcfcf2f39e30e3b3940280c737). This is an exact K4,4-to-A7-to-E8 dictionary, not an identification with arbitrary tournament metagraphs or a result on prime gaps.
