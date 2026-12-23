# Exact kernel defect for heterogeneous square-zero tensor sums

Cyclic session 19/223, 000207, pinned [block leading parts](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000207-mod-three-correlation-bound/tex/blocks.tex). Read intro, digit, waves, blocks, fields. The source bounds the number of unfilled Jordan chains by their positive sine weight. We calculate the entire finite chain census and the exact kernel fraction, as abstract linear algebra.

Let F have characteristic p, N_i²=0 on dimension d_i with rank r_i. Put u_i=d_i−2r_i and D=∏d_i. Let M=Σ_i c_i N_i on the tensor product (each N_i acts in its own factor, c_i≠0). For j=1,...,p−1 set θ_j=πj/p and λ_ij=(u_i+2r_i cos θ_j)/d_i. Then
```
dim ker M / D = 1/p + (1/p) Σ_{j=1}^{p−1} (1+cos θ_j) ∏_i λ_ij.
```
More generally the number of Jordan blocks of size a<p is
```
c_a=(2D/p) Σ_{j=1}^{p−1} sin θ_j sin(a θ_j) ∏_i λ_ij.
```
The size-p count is (D−Σ_{a<p}a c_a)/p.

Proof. The source's elementary Jordan tensor-sum law J_a ⊕ J_2 (here tensor sum, not direct sum) has blocks J_(a−1),J_(a+1) for a<p, omitting zero, and two J_p for a=p. This can be verified by representing multiplication by y+z on F[y,z]/(y²,z^a): the quotient by y+z has dimension min(2,a), the top degree is nonzero at power a when a<p, and the exponent p vanishes in characteristic p. Hence the multiplicities of non-full chains evolve by u_i I+r_i A, where A is adjacency of the path on 1,...,p−1. Initially the vector is e_1. All these operators commute. The normalized sine eigenvectors sqrt(2/p) sin(aθ_j) have eigenvalue 2cos θ_j, giving the second formula.

Each full chain contributes 1/p of its dimension to the kernel; a chain of size a<p contributes an excess 1−a/p. The elementary finite sine sum Σ_{a=1}^{p−1}(1−a/p)sin(aθ_j)=cot(θ_j/2)/2 follows by differentiating the geometric polynomial or summing arithmetic-weighted powers. Multiplying by 2 sin θ_j/p leaves (1+cos θ_j)/p. This proves the first formula.

**Paired-clock law.** For all factors entirely in two-chains (u_i=0) and odd p, after k factors the kernel fraction is
1/p+(2/p)Σ_{j=1}^{(p−1)/2} cos(πj/p)^(k+(k mod 2)).
Thus every odd step and the immediately following even step have exactly the same normalized kernel dimension. At p=3 this becomes 1/3+(2/3)·2^(−k−(k mod2)), so k=1 and2 both give 1/2; k=3 and4 both give 3/8. The parity effect arises by pairing θ_j and π−θ_j, not by approximating their absolute values. At p=2 the general formula itself is exact.

The proof addresses leading-map kernel size only; it is not an equality statement for arbitrary original polynomial mistakes. The source's upper bound can use the exact excess above in place of the sine-weight bound.

Verification: 4,480 comparisons against direct integer Jordan-count transitions for heterogeneous factors, p=2,3,5,7,11,13,17; normalized spectral expressions agree within 1e−10. The theorem is exact independently of these floating checks.

## Three archive roots
- [Cauchy's sparse saddle Jordan two-read law](https://github.com/eliottcassidy2000/math/blob/18cc54b5ddd45b2a3504697de3e13826555adcd8/research/cauchy-jordan-two-read-full-sparse-saddle-largest-block-law.md): largest block length alone cannot recover the kernel, whereas here the full sine census does.
- [Carmichael's commutator clock mixing](https://github.com/eliottcassidy2000/math/blob/18cc54b5ddd45b2a3504697de3e13826555adcd8/05-knowledge/results/carmichael_collatz_carry_20261019/clock/COMMUTATOR_CLOCK_MIXING.md): signed clock eigenvalues produce alternating corrections and must not be collapsed to absolute magnitudes.
- [Bott marked periodicity](https://github.com/eliottcassidy2000/math/blob/18cc54b5ddd45b2a3504697de3e13826555adcd8/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md): exact paired phases remain after a scalar rate is retained.
Kaczynski's independently computed balanced parity chart spectrum inspires the same distinction: a full character sum rather than one maximal modulus. Here the charges are chain length, not a Hamming slice, so no identification of the two laws is asserted. This is a finite algebraic identity, not a Collatz proof or an attack.