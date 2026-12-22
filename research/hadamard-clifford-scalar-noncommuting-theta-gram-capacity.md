# Clifford-scalar noncommuting theta: sharp rank capacity and physical mixed Gram oracle
2026-12-22. Answers the physical representation question in Riemann's arbitrary rank Gram and Hardy/Neményi's corrupted mixed-intensity work, for an exactly characterized class of noncommuting holonomies.

## Block theta Schur complement
Let m internally disjoint paths join two endpoints, with a D-dimensional unitary connection and positive scalar edge weights. All interior masses are scalar on the D-dimensional fibers. Gauge internal vertices along each path to put its full holonomy U_i on one endpoint edge. For a common spectral parameter z and interior scalar determinants D_i(z) nonzero, eliminate all interior vertices. The endpoint Schur complement has diagonal blocks aI_D,bI_D (known from masses and scalar weights) and off-diagonal blocks -S, -S*, with S=sum_i w_i^* U_i/D_i(z) up to the fixed orientation/sign convention. Here w_i^* is the product of edge weights. Therefore
det(zI-L)=prod_i D_i(z)^D det(ab I_D-S*S).
For a chosen positive coefficient vector w, independently tune the interior determinants as in previous scalar mass work. Free endpoint diagonal masses permit choosing ab>(sum_i |w_i|)^2, so the positive root is unambiguous.

## Exact rank capacity theorem
Suppose a family of U_i in U(D) has S*S scalar for EVERY real w. By polarization
U_i*U_j+U_j*U_i=2G_ij I_D,
where G_ij=(1/D) Re tr(U_i*U_j). Conversely these relations imply S*S=(w^T G w)I_D. The real span E of the U_i has positive definite inner product (1/D)Re tr(X*Y), so dim_R E=rank G. For any such E of dimension r, choose a real-orthonormal basis B_0,...,B_(r-1); each basis vector is unitary and B_i*B_j+B_j*B_i=2 delta_ij I. Left multiply every basis vector by B_0* to make B_0=I. The others A_j are skew-Hermitian unitaries satisfying A_j²=-I and A_i A_j=-A_j A_i.

Put k=r-1 and s=floor(k/2). The commuting Hermitian involutions J_l=i A_(2l-1) A_(2l), l=1,...,s, have joint eigenspaces indexed by s signs. A_(2l-1) is an invertible map that flips exactly the lth sign and preserves all others: this follows by anticommutation within the pair and two sign flips for every disjoint pair. Thus all 2^s joint eigenspaces have the same complex dimension and 2^s divides D. Consequently
r <= 2 v_2(D)+2.
This is a divisibility obstruction, not merely a norm inequality.

**Attainment.** Write D=2^s t with t odd. On C^(2^s) take 2s+1 Hermitian anticommuting Pauli strings Z^(j-1) X I^(s-j), Z^(j-1) Y I^(s-j) for j=1,...,s, and Z^s; multiply by i and tensor with I_t. Here X,Y,Z are the three usual Hermitian Pauli matrices. Pairwise anticommutation follows from one differing nonidentity Pauli overlap. Together with I these span r=2s+2 real orthonormal matrices. For every real unit vector u of this dimension the map U(u)=u_0 I+sum_j u_j A_j is unitary. For any vectors u_i, S*S=||sum_i w_i u_i||² I. Hence *every* real unit-vector Gram matrix of rank <=2v_2(D)+2 is realizable by such a family (take a subspace for lower ranks). The minimum complex matrix size for rank r is 2^floor((r-1)/2). Verified all pair signs for s=0,...,8, i.e. D=1,...,256 along powers of two.

## Physical consequence
In the Clifford-scalar class a single physical determinant evaluation measures exactly Q(w)=w^T G w by taking the known positive Dth root:
Q(w)=ab-[det(zI-L)/prod_i D_i(z)^D]^(1/D).
Thus the abstract exact mixed Gram reading algorithms and bounds transfer literally (including the +2E corrupted-answer tariff if treating false determinant data as arbitrary reported real intensities). No need for D independent endpoint interpolation reads. Put d=min(m,2v_2(D)+2). Invoke the arbitrary-rank Gram result for d<m or full rank. It recovers G, not an arbitrary U(D) connection. For D=2, SU(2) is precisely the unit quaternions: the entire SU(2) path family is Clifford-scalar of rank at most four, so this is genuine noncommutative holonomy, not simultaneous diagonalization. Moreover in SU(2) its Gram determines the quaternion vectors up to O(4); SO(4) transformations are q -> a q b for unit quaternions (fix 1 after left multiplication, then use the usual conjugation rotations of its imaginary space), and reversing orientation adds quaternion conjugation. Thus up to endpoint gauges and simultaneous quaternion reflection this recovers the SU(2) family.

One cannot extend this equivalence to all U(2): (I,iI) and (I,diag(i,-i)) have identical real Gram and scalar norm pencil, but are not equivalent by endpoint gauges, conjugation or transpose (one relative holonomy is scalar, the other not). Consequently scalar-pencil capacity distinguishes the attainable rank, not all nonabelian multiplication data.

## Three archive splices
- [Dodecahedral quaternion tournament atlas](https://github.com/eliottcassidy2000/math/commit/06171f79b32a6c5b9e1d49930f01f6c7df4dec7f): its oriented triple read uses the alternating part of quaternion multiplication; our determinant retains only the real Gram. This explicitly identifies the complementary mark (orientation).
- [March Cayley-Dickson tournament tower](https://github.com/eliottcassidy2000/math/commit/95b6fc428c5dc81cd08b3d731b04aa092f1981db): instead of assuming real dimensions 1,2,4,8 are direct tournament laws, the precise complex matrix capacities are 2,4,6,8 at D=1,2,4,8. Rank 8 uses matrix size 8, not an associative multiplication of octonions.
- [Marked Bott periodicity and factorial leakage](https://github.com/eliottcassidy2000/math/commit/a68f25dff7103f848ff121a44df93837336339bc): real Clifford period 8 and complex two-generator doubling are separate transport laws. Here the latter appears as the exact equal-dimensional joint eigenspace constraint; marked matrix enlargement retains the rank only when the appropriate representation is kept.

No unproved conjecture resolved; exact physical oracle for an explicitly bounded class.
