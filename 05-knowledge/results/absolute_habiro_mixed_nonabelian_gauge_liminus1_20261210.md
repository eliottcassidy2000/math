# Classifying finite-precision-trivial unipotent connections on the mixed curved model

December 10, 2026. [Euler's layer construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796910999195409) shows that any finite list of invisible degree-one classes can be put on the first superdiagonal of an integral flat log connection trivial modulo every p^N. Here we classify the resulting gauge groupoid by horizontal transition sequences and compute the exact rank-three fiber and its Frobenius-stable points. This is the explicit coefficientwise log model, not a comparison with the actual Habiro chart.

## The gauge descent register

Let R be the mixed curved ring, R_N=R/p^N, and H_N=ker(d:R_N→Ω¹_N) for the two logarithmic derivations. At exponent w=(a,b) its coefficient is annihilated by both a and b mod p^N: equivalently it is divisible by p^(max(0,N−min(v_p(a),v_p(b)))) if w≠0, with the original curved support restriction. At w=0 the coefficient is unrestricted. The inverse limit of H_N is exactly Z_p (all nonconstant integral horizontal coefficients vanish). Its additive lim¹ is the invisible degree-one group K by the ordinary inverse-limit exact sequence for the degreewise-surjective log complexes, as in the [Frobenius resolvent](absolute_habiro_mixed_global_ghost_frobenius_spectrum_20261210.md).

Fix n. Consider strictly upper triangular matrix one-forms Ω satisfying dΩ=Ω∧Ω, with gauge maps the upper unitriangular matrices over R. Restrict to those for which at every finite stage there is a gauge G_N∈UT_n(R_N) with dG_N=Ω_N G_N. For an adjacent finite comparison use
    C_N = G_N^(-1) · overline(G_(N+1)) ∈ UT_n(H_N).
The equation dG_N=Ω_N G_N makes C_N horizontal. Changing the finite gauges by right-horizontal matrices h_N changes C_N to h_N^(-1) C_N overline(h_(N+1)). Integral gauges do not change this class.

Every sequence (C_N) of such horizontal matrices occurs: starting with any G₁, lift G_N C_N to G_(N+1) using the surjection on coefficient arrays (a unitriangular lift is automatic). Then dG_N G_N^(-1) is a compatible sequence because C_N is horizontal, and yields one flat integral form. Two sequences are equivalent precisely when their forms are integrally gauge-equivalent: after aligning the transitions by the indicated change in h_N, the matrices G′_N G_N^(-1) are compatible and give the integral gauge. The same argument for morphisms gives the full groupoid of sequences and horizontal changes, not only a bijection of isomorphism classes. At the level of classes it is the explicit nonabelian lim¹ of UT_n(H_N). Nothing in the construction treats the H_N transitions as surjective; it is the larger coefficient rings R_N whose transitions supply the lifts.

## Rank three: the exact hidden fiber

UT₃ has coordinates (a,b,z) with product
    (a,b,z)(a′,b′,z′)=(a+a′, b+b′, z+z′+ab′).
The two adjacent classes x=[(a_N)], y=[(b_N)] form a surjective map from gauge classes onto K². Above a fixed pair (x,y) the fiber is a torsor for
    K / (Z_p x + Z_p y).
To see this, choose representatives a_N,b_N and retain the central parameter (z_N). After arbitrary horizontal changes aligning the adjacent representatives, any further horizontal change must have compatible first two coordinates. They are constants A,B∈lim H_N=Z_p. Its effect on z_N is addition of B a_N−A b_N plus the central additive transition difference. The additive transition difference cuts out K, and the constants give precisely the two displayed directions. All central sequences are allowed in this calculation. In particular, with x=y=0 the whole K survives, so first-superdiagonal readings alone can miss an arbitrary integral class despite every finite reduction being trivial.

An automorphism of an object projects to precisely the pairs (A,B) satisfying Bx−Ay=0 in K, and the kernel of this projection is the constant central Z_p. This follows from the same central transition equation. For example, if x,y are Z_p-linearly independent the automorphisms are only the constant center.

## Frobenius-stable lifts exist in rank three

The construction commutes with Frobenius pullback; on K it is the shift S from the [integral resolvent](absolute_habiro_mixed_global_ghost_frobenius_spectrum_20261210.md). If x and y are fixed, the rank-three fiber is stable, and Frobenius acts affinely on the torsor with linear part S on K/(Z_p x+Z_p y). The operator 1−S is surjective on K and hence on that quotient: solve by raywise prefix summation, using an extra p^j after j shifts to preserve curved support in the divided model. It follows that the affine action on the fiber has a fixed point. In other words, the adjacent classes can be realized by an integral finite-precision-trivial rank-three connection carrying an isomorphism to its Frobenius pullback. This asserts existence, not a canonical choice of gauge or Frobenius structure. The same argument works for a fixed positive iterate.

## Arbitrary length and marking versus the underlying gauge groupoid

The existence argument works at every length, with no restriction to the particular models in [Euler's explicit marked construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796911066595369). Truncate UT_n at successive superdiagonals. Each step is a central extension whose kernel is an additive product of copies of H_N, and the induced `lim¹` map is onto because each individual horizontal quotient map on these truncated matrix entries has a setwise lift. Above a fixed class, aligning its lower transition representatives lets additive K in each new central coordinate act transitively. This action commutes with Frobenius if one also applies S to the K-parameters. A fixed lower class therefore has a fixed lift: if Frobenius moves a chosen lift by c∈K^r, choose d∈K^r with (1−S)d=c and translate the lift by d. This gives existence through every superdiagonal, or for any positive Frobenius iterate, because the corresponding 1−S^m is also onto.

This classification is for the **unmarked** integral gauge groupoid. The [concurrent normal form for the Frobenius-marked matrix](https://github.com/eliottcassidy2000/math/blob/750bfe62dc8b0d4cac1226cc3d6e005bd1a99447/05-knowledge/results/fermat_habiro_curved_unipotent_frobenius_normal_form_20261210.md) retains extra isomorphism data. Above an S-stable rank-three adjacent pair x,y the unmarked fixed central parameters form a torsor for (K/L)^S, L=Z_p x+Z_p y. They fit into
    0 → K^S/L → (K/L)^S → L → 0,
where the right map sends a representative k to (1−S)k. Surjectivity uses the integral resolvent again; well-definedness uses that S fixes L. So taking fixed classes *after* quotienting by the lower entries need not equal merely quotienting the already-fixed central classes.
