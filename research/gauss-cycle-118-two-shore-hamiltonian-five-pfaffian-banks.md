# Two-shore Hamiltonian generating function from five bordered Pfaffian banks

Cycle 133/223 · 000118 (manifest only; independent tournament algebra). The missing run information in 117 has an exact small interface. We derive it for any tournament and any two-shore partition, not just the extremal geometry. The unmarked Hamilton count is the rank-one specialization of a rank-two matrix formula.

Let S be the tournament skew ±1 matrix. Weight each crossing arc by z, internal arcs by1; call the weighted adjacency A_z and weighted skew S_z. Let Y=diag(y_i) with commuting square-zero variables y_i²=0, U=[1_shore1,1_shore2] (two indicator columns), C=[[1,z],[z,1]]. Then 2A_z=U C Uᵀ−I+S_z. Define
 Q=Uᵀ(I−YS_z)^(-1)Y U, a 2×2 matrix,
 L=Q11+Q22+Q12+Q21, T=Q11+Q22+z(Q12+Q21), Δ=det Q.
For every vertex subset V of size n, write H_V(z)=Σ Hamilton paths on V z^(cross steps), with the empty path excluded. The exact all-subset polynomial relation in the square-zero ring is
 Σ_(V nonempty) 2^(|V|−1) H_V(z) y_V
  = [L−2(1−z)Δ]/[1−T+(1−z²)Δ].
Coefficient of y_all gives the complete run-register polynomial, not merely the number of paths.

## Matrix proof
The directed walk generating expression 1ᵀ(I−2YA_z)^(-1)2Y1 records vertex-simple paths because any repeated vertex squares its variable to zero. Each length-n vertex path contributes 2^n y_V. As Y²=0, factor I−2YA_z=(I+Y)(I−YS_z−Y U C Uᵀ); the extra factor cancels when applied to Y. Solve the two-shore Woodbury identity:
 Uᵀ(I−YS_z−Y U C Uᵀ)^(-1)Y U = Q(I−C Q)^(-1),
which follows simply by expanding the resolvent or multiplying the equations. Since 1=U(1,1)ᵀ, divide the walk expression by2 to get 1ᵀ_2 Q(I−CQ)^(-1)1_2. In dimension two, det(I−CQ)=1−tr(CQ)+(1−z²)Δ. Also adj(I−CQ)=I−adj(CQ), Q adj(CQ)=Δ adj C, and 1ᵀ_2 adj C1_2=2(1−z). This gives the claimed formula.

## Actual square-Pfaffian banks, not merely formal inverse
Let D0=det(I−YS_z). For any real marked column v and two-column U build
 N_v = det [[I−YS_z,Yv],[-vᵀ,0]],
 N_U = det [[I−YS_z,YU],[-Uᵀ,0_2]].
By Schur complements N_v=D0·vᵀ(I−YS_z)^(-1)Yv; N_U=D0 Δ. Expanding selected rows of each determinant:
- D0=Σ_(|B| even) Pf((S_z)_B)^2 y_B;
- N_v=Σ_(|B| odd) Pf([−(S_z)_B,v_B;−v_Bᵀ,0])² y_B;
- N_U=Σ_(|B| even) Pf([−(S_z)_B,U_B;−U_Bᵀ,0_2])² y_B.
Every matrix displayed inside Pfaffian is skew, and the determinant expansions select precisely these principal subsets; all nonzero terms are literal squares. Put N1=N_(shore1), N2=N_(shore2), Nall=N_(all), N12=N_U. Then the generating expression is the quotient of five square banks:
  [Nall−2(1−z)N12] /
  [D0−N1−N2−z(Nall−N1−N2)+(1−z²)N12].
No matrix eigenline splitting is required. At z=1 it collapses to Nall/(D0−Nall); exactly the two-root bank drops out.

## The mixed register that the unmarked case misses
By signed-path reversal, on a subset of k vertices the Q21 coefficient equals (−1)^(k−1) times the Q12 coefficient. Thus write Q12=E+A, Q21=E−A, where E is supported on odd cardinalities, A on even. Then Δ=Q11Q22−E²+A². The antisymmetric even register is invisible to the rank-one specialization z=1, but present in the two-root determinant for general z. In particular if G(z) is the generating expression above, differentiate exactly at z=1:
 G'(1)=[L'(1)+L(1)(Q12(1)+Q21(1))+2Δ(1)]/(1−L(1))².
The mixed two-root term is therefore present in the first cross-run moment, with known scale, even though it is absent from the total H. The prime-side intuition of two charts missing a mixed direction has a literal combinatorial analogue here.

A simple check for one vertex in each shore: the degree-two coefficient is 2z (since H=z), matching the formula. For the 11-site inversion in 117, differentiating the polynomial would reproduce the cross-step weighted sum of the exact run coefficients; this identity is universal rather than a sample correction, but does not assert that a fixed finite number of run moments determines Chan–Pak reachability.

Historical roots: [star-affine alternating principal Pfaffians](https://github.com/eliottcassidy2000/math/commit/a1e660836836ad37859d39f0d1a57542dcfa883a), [marked wild Schur overlap](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b), [exact shortest Gilbreath mixed direction](https://github.com/eliottcassidy2000/math/commit/f1e18ca68e3520c9781e4140bc5b9e2b97e45c25). This is the requested literal matrix→tournament→overlap algebra dictionary; it separates aggregate path count from marked cross-gluing information.
