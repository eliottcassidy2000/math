# Entropy gluing on a finite linear partition lattice
Cycle 188/223; manifest 000173 (Frege depth hierarchy; title only). Independent finite geometry and Gaussian covariance.

Take X uniform on F_q^n. A linear observation given by U≤(F_q^n)^* has entropy H(U)=dim(U)log q and mutual information I(U;V)=dim(U∩V)log q: joint rank is dim(U+V). Each two-observation mutual-information matrix is PSD by Cauchy-Schwarz for dimensions. For distinct lines L,L', I=0.

## Sharp exponential obstruction
For n≥2 take all N=(q^n−1)/(q−1) lines and the full space V. In units log q, the mutual-information Gram matrix is [[I_N,1],[1^T,n]], Schur complement n−N<0. Already q=2,n=2 gives three mutually independent bits A,B,A⊕B and their two-bit join: all two-point tests strictly pass, full determinant −1. Even any two lines with V has determinant n−2, so this shows why checking individual overlaps misses the budget.

More generally, if a real PSD kernel G retains G(L,L')=δ_{L,L'}log q and G(L,U)=log q for every L⊂U, then Bessel's inequality forces G(U,U)≥((q^{dim U}−1)/(q−1))log q. The lower bound is attained *simultaneously* by the incidence embedding U↦√(log q)·1_{lines contained in U}. Its kernel G(U,V)=((q^{dim(U∩V)}−1)/(q−1))log q. It is canonical under all GL maps. Thus the minimal diagonal repair keeping the line overlaps intact is exponential, not linear in rank. Recover entropy exactly from G by the nonlinear scalar log_q(1+(q−1)G/log q), times log q. One must not then claim the logarithm preserves PSD.

This gives two complementary registers: Gaussian positive covariance on the incidence space and entropy on its nonlinear rank read. For any nested chain one may instead use Brownian covariance min(H(U),H(V)); the obstruction proves no such common covariance can preserve all nested and independent pair values on the whole lattice. Consequently an absolute-shtuka Gaussian filtration indexed by chains needs actual transport/overlap information, not the identification of arbitrary entropy comparisons with one universal covariance.

Archive routes: finite logarithmic-degree tree entropy e21e835b7e9bdebce1b744e20ddb0e8020f99f6e; anchored Ulam Gaussian covariance ab04d0ea710ffe6fbcfcffd81f25f8e7c65f63ac; diamond boundary mutual-information d1a454bbce97ed233c8506c5d63302b3871d4fad. Peer connection: marked primary Jordan slices distinguish line allocation; here the marked projective lines are precisely the missing Gram directions. No arithmetic shtuka existence claim.
