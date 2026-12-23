# All dimensions: unrestricted rank-two unitary Frobenius variance, only n=5 nontrivial (pass 171)

Directory 000110: operational technology excluded. Independent extension of [complete d5 solution](https://github.com/eliottcassidy2000/math/commit/3cc699c115334e1d99ab63de21e62e817de3c4cb) and Gauss's equal-diagonal balanced frame existence. We now close minimum over ALL complex rank-two projections P in every ambient dimension n>=2, for U=alpha I+beta P with distinct unit-circle eigenvalues alpha,alpha+beta.

For n>=6 exact global sum-of-squared deviations of principal two-minors is

    |beta|^4 * 2(n−4)/(3 n²(n−1)),

and equality FORCES equal leverage 2/n and balanced tight Bloch sphere frame. Thus unrestricted diagonal retuning only creates exceptional nontrivial geometry at n5. At n2,3,4 minimum zero; at n5 the three exact phases from pass170. At n4 opposite eigenvalues the zero-loss boundary has a larger explicit continuum (below).

## New all-d lower bound (no equal diagonal restriction)
Put p_i=Pii, sum p_i=2, S=sum p_i², S0=4/n, D=S−S0. Represent nonzero rows by weighted unit Bloch n_i; sum p_i n_i=0. Let M=sum p_i² n_i, R=sum p_i² n_i n_i^T. Principal minor e_ij= p_i p_j(1−n_i·n_j)/2. Then

    sum_{i<j} e_ij² = (S²−2||M||²+tr R²)/8
                    >= S²/6−S D/4
                    = S0²/6 + D(S0−D)/12.

Here tr R²>=S²/3; and M=sum (p_i−2/n)p_i n_i, so ||M||²<=D*S by Cauchy. For 0<D<S0 the extra is strictly positive. If D>=S0, use independent row-margin inequality sum_{i<j} e²>=S/[2(n−1)]>=S0/(n−1)>S0²/6. Thus in every case sum e²>=S0²/6, equality requires D=0 and R isotropic (where M=0 automatically). Note this lower bound for plain projection wedge weights itself holds even n5 but cannot attain tightness there.

For unitary U, exact variance identity of pass163 gives normalized variance =sum e²−1/binom(n,2)+[(n−2)/|beta|²−1]D. For n>=6 the coefficient is nonnegative because |beta|²<=4. The preceding strict D-bound therefore forces D0, with final baseline S0²/6−2/[n(n−1)]=2(n−4)/(3n²(n−1)).

Attainment for EVERY n>=6: split m=floor(n/2), k=n−m >=3. Use a regular m-gon at height sqrt(k/(3m)) and a regular k-gon at height −sqrt(m/(3k)) on S², arbitrary relative angular rotation. Their first moment zero, both planar quadratic moments isotropic by regular polygon rotations, combined vertical moment n/3, hence balanced tight. Lift each to normalized spinor with leverage2/n. This is explicit, not limited to Platonic sizes.

## Small dimensions
n2 one principal minor gives zero variance. n3 complementary principal minor of unitary U equals det(U) times conjugate diagonal entry, so equal leverage attains zero; n4 regular tetrahedron Bloch frame gives zero. For n4 and |beta|²<4, metric on edge errors is strict (row-space coefficient 4/|beta|²−1>0) so zero iff e_ij=1/6, hence p=.5 and tetrahedron.

At n4 and |beta|²=4, row-generated directions have zero coefficient while row-nullspace has coefficient1. Thus zero variance iff

    e_ij=(p_i+p_j)/2−1/3, sum p_i=2

with actual realizability. Complete criterion: e>=0 and the three lengths sqrt(e12 e34),sqrt(e13 e24),sqrt(e14 e23) obey triangle inequalities. Necessity is the single complex Plücker relation z12 z34−z13 z24+z14 z23=0 for normalized wedge; sufficiency choose phases satisfying triangle (each product pair uses distinct variables), then decomposable normalized 2-form yields rank2 P, and its row sums yield exactly p. This includes tetrahedron but also boundary charts such as p=(1,1/3,1/3,1/3). Thus opposite phase at dimension4 has a true zero-loss continuum.

Summary: n5 uniquely exhibits positive sharp equal-diagonal defect AND a nontrivial unrestricted phase transition; n>=6 equal diagonal is FORCED by global optimality, not an assumption. Entire dimension/phase minimum is now known for rank-two unitary two-eigenvalue family. No claim for higher projection rank or arbitrary normal matrices.

## Atlas roots
- [Berggren quartet harmonic split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-harmonic-quartet-first-split-petersen-axis.md): the four-axis critical chart has a special extra freedom.
- [Anchor-chain Smith phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchor-chain-smith-mixed-four-phase-tower.md): complementary cost retained under gluing.
- [Adaptive mass-lattice retuning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-mass-lattice-third-order-dead-zone.md): mass transfer helps only if actual second-order penalty permits.

This extends Gauss's balanced-frame existence to the unrestricted projector minimization, completing the rank2 finite variance problem across dimension. It is a local Frobenius comparison calculation, not a global arithmetic shtuka proof.
