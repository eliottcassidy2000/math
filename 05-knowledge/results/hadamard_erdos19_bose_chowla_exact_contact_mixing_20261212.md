# The Bose–Chowla contact graph mixes across a bank in exactly two steps

The same reflection framework permits [extremely slow high-girth towers](./hadamard_erdos19_high_girth_no_spectral_gap_single_tower_20261212.md). Its one-layer Bose–Chowla chart instead has an exact, fast mixing law. Let q be an odd prime power, L=q²−1, H the order-(q−1) subgroup of the cyclic exponent group, and D the q marks of a trace line, translated if desired to sum one. Use contact i→i−D between the banks.

Let A be the red-to-blue incidence matrix and B the block matrix supported on pairs in the same H-coset (including the diagonal). Each non-H difference occurs exactly once and no nonzero H-difference occurs. Thus
```
AA^T = q I + J − B.
```
The spectra separate three spaces: constants, functions summing to zero inside every H-coset, and functions constant on H-cosets with global sum zero. The adjacency eigenvalues of the bipartite graph are ±q once each, ±√q with multiplicity (q+1)(q−2) each, and ±1 with multiplicity q each. In particular the normalized nontrivial positive adjacency maximum is 1/√q. Signs are handled by the bipartite period, not by ignoring an eigenvalue; use the two-step walk when measuring mixing in one bank.

Starting at a marked red hub, the two-step law has mass 1/q at that hub, zero at the other q−2 members of its H-coset, and 1/q² at every other hub. Its exact total variation from uniform on the red bank is
```
1/q − 1/(q²−1).
```
Before that, the one-step law is uniform on its q blue neighbours, with total variation exactly 1−q/(q²−1) from uniform on blue. Thus in the q→∞ family the walk is almost unmixed at one step and already close at two. This does not say that a fixed-degree high-girth tower mixes in bounded time.

The distance census is equally rigid. Other same-bank cosets have distance two, members of the starting H-coset other than the start have distance four, and every nonneighbour on the other bank has distance three. For the last assertion, (AA^T)A=qA+qJ−BA, and BA has entries 0 or 1: the trace line picks one representative of each projective direction but the trace-zero direction. Hence every red-to-blue pair has a three-step route. For a member of the starting coset, a four-step route follows by choosing any intermediate hub in a different coset. In order of distance from any hub, the layer sizes are 1, q, q²−q, q²−q−1, q−2.

The omission of an entire multiplicative subgroup, rather than a few unrelated missing differences, is exactly what makes both the spectrum and the fast mixing simple. The clock-86 shapes have no such subgroup; this diagonalization argument cannot just carry over with a different modulus.
