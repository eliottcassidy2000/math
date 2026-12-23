# Universal modular phases of score-preserving XOR tournament palettes

Source [000207 mod-three correlation](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000207-mod-three-correlation-bound/tex): all seven substantive TeX sections read (intro, digit, waves, blocks, fields, circuits, open). The source uses exact leading multiplication ranks (inclusion matrices) for a missed binary digit, blends adjacent frequencies, and tensor-powers away the prefactor. Fermat's heterogeneous-frequency extension applies to independent cycle flip bits. In contrast, physical arc labels in an affine tournament bank may overlap as XORs; this note gives an exact sharp obstruction to generalizing that product bound blindly.

## 1. Every modular function is a reversal count, and its exact mutable-arc tariff
Fix an odd integer modulus m>=3 and a latent address z in F2^k. In a same-labelled-score affine family through T, each physical arc reverses according to a binary label a dot z. By the [209 Eulerian label theorem](https://github.com/eliottcassidy2000/math/commit/ea2ac614deb615f334381dacd32d1e0783103aae), the arcs with any one nonzero label must be a directed balanced subgraph. Write w_a for its cardinality, taking zero if unused. Then physical Hamming distance from the base, modulo m, is
```
W(z) = sum_(a!=0) w_a <a,z> (mod m).
```
Here the pairing is the integer 0 or 1, not a linear form over Z/m.

**Theorem.** Every function W:F2^k→Z/m with W(0)=0 has a unique such weight residue vector (w_a mod m). It is
```
w_a = -2^(1-k) sum_z W(z) (-1)^(a.z) mod m,  a!=0.
```
Indeed 2 is invertible mod odd m (primality unnecessary), and the Walsh matrix squares to 2^k I. Using a dot z = (1-chi_a(z))/2 gives the formula. The zero-value normalization determines the constant Fourier coefficient.

Let S={a:w_a nonzero mod m}, r=dim_F2 span S, and for each nonzero residue b put L_m(b)=least integer >=3 congruent to b mod m. The exact minimum number of **mutable physical arcs**, over all injective rank-k affine same-score tournament realizations, allowing enough vertices, is
```
sum_(a in S) L_m(w_a) + m(k-r).
```
Necessity: every nonempty Eulerian label class has at least three arcs. The residues of the active classes are unique; to get rank k one needs >=k-r further labels with residue zero, each costing at least m arcs (m>=3). Sufficiency: choose an odd prime q>=m+2 and a sufficiently large affine space F_q^D. Its lines partition the edges of the complete graph into K_q. Assign a distinct line to each active label and each of k-r spare independent labels; on that line select a simple cycle of the required length L_m or m and orient it cyclically. All remaining edges of the line have even vertex degrees, so orient each residual Eulerian component by directed cycles. On every line every vertex is balanced, hence the whole tournament is regular and stays regular on all flips. The chosen cycles are the entire mutable support. This realizes the lower bound exactly, regardless of how much additional frozen structure is needed. We do not assert an optimal number of vertices.

## 2. Exact linear information rank
The minimum number of fixed binary linear probes of z which determine W(z) mod m is exactly r. A direction h invisible to W means W(z+h)=W(z) for every z; Fourier uniqueness implies (chi_a(h)-1)w_a=0 mod m for all active a. Since 2 is invertible, h must annihilate S. Conversely this annihilator preserves W. A linear probe bank with kernel contained in that annihilator is necessary and sufficient; choose a basis of span S.

Thus mod-m numerical ambiguity and physical XOR rank are completely distinct. One may carry extra dormant labels (full injection) with exactly m physical arcs for each unused dimension.

## 3. Full projective palette: exact low-degree correlation reversal
Give every nonzero label the same active weight w (mod m). For z!=0 precisely 2^(k-1) labels evaluate to 1. Thus W(0)=0 while W(z)=t=w*2^(k-1) mod m for all other z. Put ζ=exp(2pi i t/m), N=2^k, c=Re ζ. For t nonzero, exact fixed linear recovery takes k probes, despite the constant phase agreeing off a single point. Adaptive exact linear recovery has worst k probes and optimal mean 2-2^(1-k) under uniform addresses. The all-zero transcript must contain k independent probes to isolate zero, and reaching probe j on that path has probability at least 2^(-(j-1)); querying basis bits until the first 1 attains the sum.

For every degree cap d<k, the exact maximal correlation of this physical phase with (-1)^P over F2 polynomials P of degree<=d is
```
max |E_z (-1)^P exp(2pi i W(z)/m)| = |1+(N-1)ζ|/N
                                  = sqrt(1-2(1-c)(N-1)/N^2).
```
In other words the constant polynomial is optimal throughout the entire range below k, and the optimum tends to one rather than zero. At d=k the maximum becomes sqrt((N-1)^2+1+2(N-1)|c|)/N.

Proof: normalize P(0)=0 by negation, let b=E(-1)^P. The correlation equals |ζ b+(1-ζ)/N|. Because P+1 is a nonzero Boolean polynomial of degree<=d, its support is at least 2^(k-d) (standard multilinear top-monomial argument). So -1+2^(1-d)<=b<=1. Squared modulus is convex in b, and its value at 1 minus that at b is (1-b)(1+b+2(c-1)/N), nonnegative if d<=k-1. At d=k the two endpoint choices correspond to same or opposite signs on zero vs all other addresses. Both are achievable.

At k=6 (64 states), modulo 3 the full 63-label bank with each cycle a square gives t=2, costing exactly 252 active arcs. Each cycle a pentagon instead gives t=1, costing exactly 315. (All triangles give t=0 and are invisible.) A 125-point affine-line realization has more than enough K5 lines. For either nonzero t, the constant-phase correlation is sqrt(1-3*63/4096)≈0.97666, despite exact information rank six. Contrast independent physical cycle flips, for which Fermat's heterogeneous-frequency theorem gives a cosine product that decays exponentially with the number of nontrivial cycles at fixed degree. The hypotheses really differ.

Even fuller universality: deleting any collection of labels from the uniform full bank changes the phase, outside the single exceptional point, by the product of inverse waves on the deleted labels. If those labels span rank r, that product factors through r independent coordinates, and its best degree-d correlation on the full k coordinates equals its best correlation on r coordinates (condition on a complementary coordinate block for the upper bound, extend for the lower). The exceptional point changes every normalized correlation by at most |1-ζ|/N. Thus missing independent labels can be treated by the heterogeneous cosine bound on the **missing**, not total, physical directions.

## Archive joins and limits
[Fermat heterogeneous named frequencies](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-tournament-alphabet.md), [two different 64s](https://github.com/eliottcassidy2000/math/blob/main/research/sudoku-64-columns-size-five-tilings-and-eight-square.md), [robust affine palettes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_tournament_palette_optimal_robust_affine_banks_20261212.md), and [signed-magnitude chamber](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gilbreath_seven_cell_exact_signed_magnitude_chamber_20261215.md). This is a standalone exact geometry/Boolean polynomial comparison. It is not an algorithm for cryptanalysis, a proof of prime signs, or a counterexample to the actual independent-bit theorem of the source. No formal build performed.
