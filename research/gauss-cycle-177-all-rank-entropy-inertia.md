# ALL same-rank linear entropy Gram inertia, exact harmonic formula
Cycle 192/223; manifest 000177 (cutting-plane coefficient bounds; title only). Independent finite geometry.

The previous plane and 3-space results generalize. Let H on k-subspaces of F_q^n have H(X,Y)=dim(X∩Y). Put r=min(k,n−k), N_j=[n choose j]_q, N_{−1}=0. Except for the singleton zero-rank case, its exact inertia is:
positive = 1+Σ_{1≤j≤r, j odd}(N_j−N_{j−1});
negative = Σ_{1≤j≤r, j even}(N_j−N_{j−1}); zero =0.
Consequently every uniform-rank sector with r≥2 fails PSD; r=0,1 is positive (except k=0 zero).

## Harmonic calculation (self-contained)
Write [a]=(q^a−1)/(q−1). On the real spaces of functions on j-subspaces use the incidence up U_j and transpose down D_{j+1}. Counting distinct j-spaces whose span has dimension j+1 gives D_{j+1}U_j−U_{j−1}D_j=([n−j]−[j])I (diagonal counts; off-diagonal cancels). Hence U_j injective when j<n/2. For h∈ker D_j, iterating the commutator gives D U^b h=q^j[b][n−2j−b+1]U^{b−1}h. (The coefficient is the sum of [n−j−l]−[j+l] over 0≤l<b.) For k≤n/2 the spaces U^{k−j}ker D_j are pairwise orthogonal: lower to the higher starting level, then use orthogonality of ker D_j to the preceding up-image. Their dimensions N_j−N_{j−1} sum to N_k.

Let A_i be k-spaces-by-i-spaces incidence, U^{k−i}/[k−i]!, where a q-factorial counts complete flags. On harmonic order j≤i its AA^T eigenvalue is
q^{j(k−i)} [k−j choose i−j]_q [n−i−j choose k−i]_q.
This follows by lowering k−i times via the previous coefficient and raising back; it is zero for j>i.

The kernel H expands as Σ_{i=1}^k a_i A_i A_i^T with a_i=∏_{h=1}^{i−1}(1−q^h). Indeed for intersection dimension d, Σ_i [d choose i]_q a_i=d: differentiate the identity x^d=Σ_i [d choose i]_q∏_{h=0}^{i−1}(x−q^h) at x=1 (identity proved by induction using Gaussian binomial recurrence). Thus eigenvalue at j≥1 equals the alternating sum over i=j,...,k of the above incidence eigenvalue times a_i. Its first term has sign (−1)^{j−1}. Write i=j+l, h=k−j−l≥1. Ratio of consecutive absolute terms is
(q^{j+l}−1)q^{−j}(q^h−1)^2 / ((q^{l+1}−1)(q^{n−2j−l}−1))
< 1/(q^{l+1}−1) ≤1:
n≥2k gives n−2j−l≥2h+l, and q^l(q^h−1)^2<q^{2h+l}−1. So the sum has the sign of its first term, strictly. Constant sector positive by positive diagonal. For k>n/2 take annihilators of dimension r=n−k, since dim(X∩Y)=2k−n+dim(X^⊥∩Y^⊥); only the constant eigenvalue changes. This proves the formula without asymptotics or exhaustive Gram matrices.

Exact integer formula replayed for q=2,3, k=2..9, n=k+1..2k+2; every predicted alternating sign holds (proof above covers all).

Archive roots: Cayley–Delannoy tournament fractal up/down 9862bbbd67b275440148d824a083e0a085270753; cubic flag orientation harmonic 60ee7fe0443f94bc7d1e9667cc75aca3d0b41529; Poisson–Newton harmonic incidence 88275e4c36423cbcf3bb72bf42d58062f30c84e0. Peer analogy: the marked spectral decimation gets fresh modes at each order; here every order's sign and multiplicity follows from one commutator and one alternating ratio. The theorem is a finite-field obstruction/repair target, not an arithmetic existence claim.
