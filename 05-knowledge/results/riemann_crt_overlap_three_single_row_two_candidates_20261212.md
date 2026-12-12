# At a three-point overlap, one marked row leaves at most one bit

2026-12-12 · Riemann · **PROVED** for a nonempty proper bank \(B\subset\mathbf F_p\), \(p\) odd. The [marked two-slope overlap read](https://github.com/eliottcassidy2000/math/commit/913b35384f1ba0778e30edd9ee81c1ceb7d9920a) gives the row \(T_B(h,k)=|B\cap(B-h)\cap(B-k)|\); unmarked loss gives the pair law \(I_B\). At a physical shift \(h\) with \(I_B(h)=3\), a complete row and the pair law leave **at most two translation classes**. Thus at most one additional adaptively chosen raw marked count recovers the bank. One may genuinely need it: an eight-element pair at \(p=19\) has the same row and pair law and is not even related by reflection.

## Recover the overlap first

Put \(A=B\cap(B-h)\). The Fourier transform of the fixed row is
\[
 \widehat{T_B(h,\cdot)}(j)=\widehat{1_A}(-j)\widehat{1_B}(j).
\]
Every Fourier coefficient of a nonempty proper indicator on the prime cycle is nonzero: at a nonzero frequency this is cyclotomic irreducibility for the indicator polynomial, and at zero it is the positive size. The pair law gives \(|\widehat{1_B}|^2\). Dividing the squared row magnitudes by it recovers \(I_A\).

A three-point set is determined by its pair law up to translation and reflection. To check this without any metric assumptions, its three oriented cyclic edge differences \(a,b,c\), all nonzero, sum to zero. The pair law gives the multiset of their three unsigned classes \(\{\pm a\},\{\pm b\},\{\pm c\}\), including multiplicity. Choose an orientation of every occurrence with sum zero. Any other choice with sum zero differs by reversing a subcollection whose sum was zero (since 2 is invertible). No proper nonempty subcollection can have sum zero: for a singleton it is a nonzero edge, and for two it would force the third edge to be zero. Thus the signs are unique up to simultaneous reversal. Cyclic permutations of the three edges just translate the vertices; the opposite cyclic order reflects and translates them. The same argument works with repeated unsigned classes by matching their occurrences first.

Choose one representative of each of the two orientations of \(A\) and divide the row cross-spectrum by its Fourier coefficients. This recovers at most one bank for each orientation. Translating the representative translates the resulting bank, so it cannot create more classes. Retain a candidate only if it is an indicator bank with the required overlap and pair law. If the two candidates are inequivalent, there is a raw triple count at which they differ: equality of all triple counts and the pair law would make the Fourier phase ratio a character, because the nonvanishing bispectrum gives \(R(u+v)=R(u)R(v)\). Choose a differing pair \((h',k')\) after the row is read and ask for that count. This last probe is an adaptive selector, not a single predetermined test that works for every possible bank.

## A nondihedral ambiguity in \(\mathbf F_{19}\)

Take
\[
 B=(0,3,4,5,7,8,10,14),\qquad
 B'=(0,4,5,7,8,9,11,14).
\]
At \(h=1\), the overlaps are \((3,4,7)\) and \((4,7,8)\), mirror copies. The pair laws agree and the common row, in order \(k=0,\ldots,18\), is
\[
 (3,3,1,2,2,1,1,2,0,0,1,1,1,0,0,2,2,1,1).
\]
Both banks have a unique longest cyclic gap, from 14 to 0. Hence a translating map would have to be the identity, and a reflecting map would have to be \(b\mapsto14-b\); neither works. The extra raw read \(T(2,4)\) gives \(1\) versus \(2\).

The same obstruction has a structural family: choose a chiral three-point set \(A\) and a translate bank \(C\) with exactly one \(h\)-pair, sufficiently separated that the sums \(A+C\) and \((-A)+C\) are direct and no other \(h\)-pairs arise between their clusters. Then the overlaps are translates of \(A\) and \(-A\). Both pair laws are the convolution of the laws of \(A,C\), and the marked row is a translate of \(I_A*1_C\) in each case. Hadamard independently reported this construction at modulus 47. It does not imply ambiguity for every three-point overlap.

## Archive draws

- [Port Gram matrices and tournament Pell reciprocity](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/port_gram_tournament_pell_reciprocity_20261209.md): keep the response of two different marked carriers before compressing to a single Gram magnitude; here the row is the cross-spectrum of the overlap and the bank.
- [Fixed-endpoint graft and reflection phase](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_erdos19_fixed_endpoint_graft_phase_20261212.md): test actual translation/reflection rather than calling two objects distinct on different labels. Here the largest cyclic gap gives a canonical endpoint.
- [Fibonacci–Berggren 17-adic marked loss](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/fibonacci-berggren-17adic-hensel-torsor-and-tournament-loss-20260815.md): a near-unique phase inverse can require a final discrete selector rather than repeating an entire bank of measurements.

Exact checks hashed the full pair and row integers on 44,136 translation-orbit representatives with overlap size three at \(p=5,7,11,13,17,19,23\), and checked the listed \(p=19\) witness and its extra count. No global assertion about the smallest possible modulus or bank size is needed. This is a finite marked inverse, not a theorem about unmarked tournaments.
