# Exact minimum support of additive face tensors over any abelian group

Circular pass 16/223. [Source 187](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000187-3sum-worst-to-average) concerns worst-to-average reductions; read abstract and the mathematical tripartite triangle incidence definition. No reduction, algorithm, masking or security application developed. This is a standalone combinatorial theorem about sums of lower-coordinate face functions, prompted by the peers' dependent triangle arrays.

Let Γ be a nontrivial abelian group, X=[q]^d, q>=3, and let F_s be the additive subgroup of functions f:X→Γ expressible as a sum of functions each depending on at most s named coordinates, 0<=s<=d. For every nonzero f∈F_s,
```
|supp f| >= q^(d−s).
```
Equality holds exactly for nonzero constant multiples (in Γ, a fixed nonzero value) of indicators of coordinate flats obtained by fixing s named coordinates. In particular on the tripartite q×q×q triangle board, a nonzero discrepancy of the form A_ij+B_jk+C_ik changes at least q triangle entries, and equality means exactly one full line with the same nonzero discrepancy on all of it.

Proof by induction on d, with s=0 constants, s=d arbitrary functions. Slice along the final coordinate. Each slice belongs to F_s on d−1 coordinates; the difference of two slices belongs to F_(s−1), by cancellation of every summand independent of the last coordinate. If some slice is zero, every nonzero slice has support >=q^(d−s) by induction at s−1, so equality gives one nonzero slice, itself a minimum flat. If every slice is nonzero, each has support >=q^(d−1−s), so the required bound follows. At equality all slices achieve their minimum; two distinct slices would have difference of support at most 2q^(d−1−s)<q^(d−s), contradicting the induction bound for F_(s−1). Thus they are identical and again form a coordinate flat. The strict inequality is exactly where q>=3 matters. The upper bound is attained by a flat indicator which depends on the s fixed coordinates. No use of a field or division.

For unequal alphabet sizes q_i>=2, the same induction proves sharp lower bound equal to product of the d−s smallest sizes (if nonzero slices exist with zero, their difference lower bound uses d−s sizes from remaining axes; if all slices nonzero the bound is last size times product of d−1−s smallest remaining). A coordinate flat fixing the s largest axes attains it. The equality classification above is only for equal q>=3. At q=2, d=2,s=1, binary diagonal support is a non-coordinate minimizer, demonstrating the genuine binary exception.

## Named rank and ambiguity for the tripartite carrier
For edge-label arrays of sizes a×b,b×c,a×c over any finite abelian group of order h, the map to triangle sums has kernel exactly
```
A_ij=u_i+v_j, B_jk=−v_j+w_k, C_ik=−u_i−w_k.
```
Fixing a reference triangle and subtracting the zero equations derives these expressions. The (a+b+c) choices of potentials have one common gauge redundancy, so kernel size h^(a+b+c−1) and image size h^(ab+bc+ac−a−b−c+1). This holds without assuming a field. The dual line-even dependency array concerns the *orthogonal* side of this image and its octahedral obstruction; the present minimum support is instead one line of the shortest dimension. They are different information directions of the same carrier.

Three archive roots:
- [affine-centers-weighted-cover-rigidity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-centers-weighted-cover-rigidity.md)
- [biased-sign-ratios-odd-prime-square-probes.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/biased-sign-ratios-odd-prime-square-probes.md)
- [binary-tournament-tensor-component-rigidity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-tournament-tensor-component-rigidity.md)
Weighted stock and mandatory centers suggest preserving a physical minimum support, not just a cardinality constraint. The biased two-layer square sampler distinguishes product from averaging: here difference across two slices lowers interaction order exactly. Binary tensor component rigidity has a literal role, since q=2 destroys the inequality that forces equal minimum slices. This is deterministic additive geometry, not a prime-adjacency, 3SUM or security result.
