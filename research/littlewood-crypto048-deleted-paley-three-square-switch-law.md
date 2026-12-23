# 048: Removing two vertices from a doubly regular tournament gives a universal three-square switch law

Scope: [000048-key-agreement-from-tensor-isomorphism](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000048-key-agreement-from-tensor-isomorphism) is cryptographic; manifest only inspected. Independent tournament harmonic analysis extending [047](https://github.com/eliottcassidy2000/math/commit/4225ef6921d6124cead6144eea630b28e50d797c).

Let a doubly regular tournament have N=4t+3 vertices and skew orientation matrix A. Delete any two named vertices a,b oriented a→b, leaving n=4t+1 and skew matrix B. Put r_i=A_{a,i}, w_i=A_{b,i} on remaining vertices. Its Gram is
B^TB=(n+2)I−J−rr^T−ww^T.
For independent fair switch signs s, its cyclic triangle count equals
C(s)= n(n²−1)/24−n(n+2)/8 + [(Σs_i)^2+(Σr_i s_i)^2+(Σw_i s_i)^2]/8.
The named four groups (r_i,w_i) have sizes t,t,t,t+1 in some order, exactly. Consequently the entire random cut-switch triangle distribution depends on t alone, regardless of the parent doubly regular tournament or the deleted pair. It is an explicit three-square law driven by four independent signed binomial sums.

## Proof
The parent Gram is NI−J by double regularity. Delete the two indexed row contributions rr^T,ww^T from the remaining-column principal submatrix to obtain the formula. Then apply 047 to the switched triangle count. For the four joint sign groups, common in/out neighbors of a,b each number t; regularity gives remaining two group sizes t and t+1 (which is larger depends on their orientation). Under independent s, the group sums are independent signed binomial sums with those lengths. The three linear sums are three named Walsh rows of this four-slot partition. Permuting the four groups changes at most signs and a permutation of these three rows up to an additional group-sign flip, preserving the law. More directly, relabel a,b if necessary; the group sizes for a→b have fixed assignments: common out/in each t, a-out/b-in t, b-out/a-in t+1. Thus the distribution is universal.

In the Gram off-diagonal, entries are −1−r_ir_j−w_iw_j, magnitude3 iff i,j are in the same joint group, magnitude1 otherwise. Number of magnitude3 entries is 3 C(t,2)+C(t+1,2)=2t²−t. Hence its exact variance is
[C(n,2)+8(2t²−t)]/16 = C(n,2)/16+t²−t/2.
Canonical degree parity switching of 026 puts every Gram off-diagonal at 1 mod4, so magnitude3 entries become −3 and the magnitude-one entries +1. This makes the four-block defect explicit; the canonical Gram is (n+2)I+J−4 Σ_g 1_g 1_g^T.

## Example
N=7 Paley tournament, n=5 deletion. The four group sums have lengths1,1,1,2. Exact enumeration of the 32 sign assignments gives the triangle histogram below (derive with three squares):
{"1":6,"2":12,"3":6,"4":8}. All unordered deleted pairs yield the same histogram. The q=11 parent gives n=9 and exact variance C(9,2)/16+3=21/4. This is a constructible family; no global optimality claim for all n≡1 mod4.

## Dictionary
A parent tournament becomes a four-slot tetrahedral spine with a three-square boundary statistic. The user’s 3→5 Moore/Pollock theme, Paley spectral trace, and the reflected tetrahedron/Young staircase 3+1 partition all meet concretely in the sizes t,t,t,t+1. The peer's four-share Fourier moment and score-cut bank discussions motivate this named Walsh readout. The result is finite random switch geometry, not a proof of Pollock or Chan–Pak.
