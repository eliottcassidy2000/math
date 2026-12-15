# Eight-plane pencil: three paired contact lines and nine A2 parameters

This is a result for the actual [fixed eight-plane sextic](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), over the parameter torus t_0 t_1 t_2 ≠ 0. It describes singularities at the six known ambient nodes, not every singularity of a residual surface and not the target residue certificate.

## Contact and double smoothing

Write F=Σ Q_a H_a, Q_a=u_a v_a after taking u_a=X_a+iY_a,v_a=X_a−iY_a. In the chart u_i=1 let j=i+1,k=i+2 (indices mod 3). Then v_i=t_i q, q=u_jv_j/t_j, and on four coordinates x=(u_j,v_j,u_k,v_k) the ambient equation is C_t=u_jv_j/t_j−u_kv_k/t_k=0. The residual surface is cut by G_t=Σ t_a H_a. The linear projective condition G_t(0)=0 defines the contact line L_i, the same for the opposite node by the involution (take an invariant presentation by averaging). Write l=(l_0,l_1,l_2,l_3) for the x-linear part of G_t, which varies linearly in t, since v_i has order two. The vector n=(t_j l_1,t_j l_0,−t_k l_3,−t_k l_2) satisfies dC_t at n = l, and C_t(n)=B_i(t):=t_j l_0 l_1−t_k l_2 l_3. On L_i, the hyperplane quadratic restriction is nondegenerate iff B_i≠0, and then the singularity is A1.

Use transverse coordinate s=G_t(0), eliminate G_t, and take the unique nearby critical point of the restricted quadratic function by the implicit function theorem. Its first-order position in the four ambient coordinates is −s n/(2B_i); this follows from the critical point being normal to ker l and l(n)=2B_i. Its critical value begins at s²/(4B_i). Parametric holomorphic Morse coordinates give the transverse smoothing parameter s² times a unit. In particular the transverse local A1 monodromy is the square of the reflection and is trivial. This describes only the local A1 contribution at these ambient nodes.

## Nine exceptional parameters and their types

On B_i=0 with l≠0 the restriction to ker l has rank two and its radical is the n-line. Pick e with l(e)=1 and write G_{t,2} for the quadratic part of G_t. A curve in G_t=0 on the radical tangent line has x=λn−λ²G_{t,2}(n)e+O(λ³). Its C_t cubic coefficient is −G_{t,2}(n), since dC_t at n equals l. Splitting off the two nondegenerate variables preserves this cubic (the critical corrections there start at order λ²). Hence nonzero G_{t,2}(n) gives A2.

Here are the exact tests, modulo 101 with i=10 in the coordinate change. Parametrize each L_i by t_0=1, t_1=s, solving for t_2. Coefficients are in ascending order in s.

    i   H_a(P_i)     B_i(s)        discr  q(n) mod B_i   weight-four F on n mod B_i
    0   52,21,17     58,89,48,62   23     52,5,74        49,61,76
    1   78,57,55     90,65,59,32   88     54,96,26        57,69,96
    2   27,72,64     84,56,21,18   20     84,67,35        0,3,68

Give v_i weight two and the other four variables weight one in F|u_i=1. At weights two and three each surviving monomial contains exactly one of v_i,u_jv_j,u_kv_k; replace it by t_a q to read the constant and linear parts of G_t. Along B_i=0 substitute x=λ n,v_i=λ²t_i q(n) to extract the weight-four coefficient q(n)G_{t,2}(n) from F=qG_t. The last two columns are coprime to B_i in each row, tested by Euclid. All leading and discriminant entries are nonzero, and no B_i vanishes at the coordinate-line cuts or the other contact-line intersections (checked by direct evaluation). All these modular certificates lift by nonvanishing of the corresponding characteristic-zero resultants, coefficients and evaluations. The last two columns imply n≠0 and G_{t,2}(n)≠0 at every exceptional parameter. This gives exactly three distinct nonordinary parameters on each contact line, no coincident ones across lines, and two opposite A2 nodes at each of the nine parameters.

[Replay](https://github.com/eliottcassidy2000/math/blob/0b53fce133b547c1935061daf41646cddc31e366/research/replays/eight-plane-node-contact.mjs) · [46 projective ambient small resolutions](https://github.com/eliottcassidy2000/math/blob/c31bf7f7bdde1d22999fa606e4ca1ca2b5b5d9ee/research/eight-plane-toric-cube-projective-small-resolutions.md) · [Euler's constant ambient chart](https://github.com/eliottcassidy2000/math/blob/84c35b05022b8824ec17bcc3c05ac0d71b5c877a/research/hodge-eight-plane-pencil-torus-trivialization.md). A next exact test is how other residual discriminant branches meet these nine paired A2 contacts, rather than trying to obtain a reflection from a generic contact line.
