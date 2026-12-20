# Prime-grid label wrap improves the quaternionic tournament gap

[The round-robin noisy triangle bank](https://github.com/eliottcassidy2000/math/blob/ee03f9c1e55fbe5f1b1b0cec2d353d5fb1aee74d/research/bsd-quaternion-tournament-noisy-triangle-bank.md) used an ordinary real parabola to obtain an n^(-6) separation between signed joint volumes. Replacing only its last coordinate by a least-residue square improves the uniform margin to **r/(64 n^5)**. The decoded sign, the switching ambiguity and the error distance are unchanged. This is a quantitative construction for the finite determinant in the [BSD manuscript](https://pdfs.assets.alphaxiv.org/2612.birch-and-swinnerton-dyer-rank-conjecturev2.pdf#page=507), not an arithmetic extraction theorem.

Take the m≤n round-robin colors with indices 0,…,m−1, and a prime m≤p<2m (Bertrand; when m=2 use p=2). For color c use the real imaginary-quaternion vector
```
v_c = (1, c/p, (c² mod p)/p),
```
where the last residue is in [0,p). This changes the real order of the areas, but not their nonvanishing: for three different colors,
```
p² det(v_a,v_b,v_c) = det[[1,a,a² mod p],[1,b,b² mod p],[1,c,c² mod p]]
                 ≡ (b−a)(c−a)(c−b) ≠ 0 (mod p).
```
The integer on the left therefore has absolute value at least one. This gives |det|≥p^(-2), rather than the cubic inverse grid spacing from the ordinary parabola. Its actual real sign is known from the labels and must be kept, not taken from the orientation of the Vandermonde residue.

Use η=1/[4(n−1)]. The label norms are ≤√3, so the Hermitian tournament matrix remains uniformly positive definite by the same row-sum bound. The two triangle volumes differ by 4rη³|det(v_a,v_b,v_c)|, at least 4r/[64(n−1)³p²] ≥ r/(64n^5). Errors strictly below half this gap decode the sign. Larger errors can still be handled by the existing tetrahedral parity decoder on the redundant bank.

The modular table stores the two coordinates with different scales, and the determinant reads the signed lift after a wrap. This is a concrete bridge to the archive's marked modular/real comparison: the finite-field test certifies nonzero area, but the actual lifted real sign, not the residue alone, is what calibrates the decoder. No optimality of the new margin is claimed.
