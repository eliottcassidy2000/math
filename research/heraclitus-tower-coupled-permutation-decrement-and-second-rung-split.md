# An ordinary Aut decrement that stays directly indecomposable for one step

[Euler's reverse-ray barriers](https://github.com/eliottcassidy2000/math/blob/a70e37761fe1bba5e7d53dabe35535a459a25424/research/euler-tower-directly-indecomposable-reverse-ray-barriers.md) and [Euclid's complete-quotient test](https://github.com/eliottcassidy2000/math/blob/8a6dd0584902e0340e9e14935a1485c7adf4159d/research/euclid-aut-reverse-rays-fixed-perfect-complete-central-quotient.md) rule out preserving a coupled clock through a normal complete core. A transitive product of complete simple groups is not itself complete: permutation of its factors supplies the missing outer action. This gives an exact **genuinely coupled** ordinary decrement, and also locates the precise second-step obstruction in this family.

Take an odd prime p, r>a≥2, n=p^a, and a complete nonabelian simple P, for example M₁₁ ([ATLAS](https://gaetan.chenevier.perso.math.cnrs.fr/ALG1/ATLAS.pdf#page=52)). Let S=P^n with coordinates indexed by Z/n. Let b∈C_(p^r) act on S as the n-cycle j↦j+1, and write U_t=(Z/p^t)^× and A=C_(p^a). Then the first three ordinary rungs are
```
G0 = S ⋊ C_(p^r),
G1 = S ⋊ (A ⋊ U_r),
G2 = [ S ⋊ (A ⋊ U_a) ] × C_(p^(r−a)).
```
Here U_t acts on A by reduction modulo p^a in G1 and by its full multiplication action in the first factor of G2; S in both is permuted by the resulting affine maps on its indices. G0 and G1 are directly indecomposable. The p-exponent of their full abelianizations is p^r and p^(r−1), respectively, so the step genuinely decrements a concrete intrinsic counter without splitting off the counter. The next rung splits: the surviving cyclic p-group is a scalar factor, not an indecomposable reverse ray.

## First Aut

The perfect derived subgroup of G0 is exactly S and hence characteristic. Aut(S)=S⋊Sym(n), because all automorphisms of each P factor are inner. An automorphism of G0 is determined by its restriction f to S and the unit k on the cyclic quotient. Indeed the required b-image is s·b^k, and s is unique because S is centerless. If the outer permutation of f is σ, the compatibility condition is σ·(j↦j+1)·σ⁻¹=(j↦j+k). This is precisely σ(j)=t+kj mod n for some t. Conversely if f=s₀σ, set the image of b to s₀ b^k s₀⁻¹; direct substitution verifies the relation and the b-order. Composition in the pair (f,k) gives the first formula. The affine carrier on the first Aut rung thus genuinely measures the rotation multiplier rather than coming from a fixed direct factor.

## Second Aut

Write Q=A⋊U_r, H=A⋊U_a, with q:Q→H the natural reduction and central kernel C. The characteristic perfect residual of G1 is S: Q is solvable. The restriction of an automorphism to S has permutation part σ normalizing H, and the map β on Q must satisfy qβ=Ad(σ)q. Conversely these conditions give an automorphism: use the given f on S and β on Q, correcting by inner conjugation in S to realize f's inner component. Uniqueness follows from the trivial center of S.

In Sym(n), H is self-normalizing. Indeed H'=A because the unit −1 commutes with the abelian unit group and gives the surjective displacement −2 on A. Consequently a normalizer of H must normalize A, whose full permutation normalizer is H. For every σ∈H choose a lift in Q: its conjugation action on Q is independent of the lift because ker q=C is central. This provides a homomorphic lift of H to Aut(Q). The remaining β satisfy qβ=q. They fix A pointwise, since Q'=A and q is injective there. Their restrictions to the unit complement are automorphisms of U_r inducing the identity on U_a, and each such restriction is permitted. These maps commute with the lifted H actions (they change any lift only by a central element), and with S. Now U_t is the product of the prime-to-p factor C_(p−1) and C_(p^(t−1)). The kernel of this unit-automorphism reduction has order p^(r−a) and is cyclic: its exponents are 1 modulo p^(a−1). This gives the second formula. The factor S⋊H is complete by the same characteristic-S argument with q the identity and H self-normalizing.

## Indecomposability and two-counter test

In either G0 or G1, any direct decomposition splits the characteristic perfect residual S into normal subgroups of the whole group. The affine action on the simple factors is transitive, so S lies entirely in one factor. Any other factor centralizes S and is contained in the central cyclic kernel of the permutation action. For G0, that kernel is a proper p-subgroup of the cyclic abelianization. For G1 it injects into the proper p-subgroup ker(U_r→U_a) of the abelianization U_r; this is proper specifically because a≥2. A nontrivial central direct factor would also split off from the abelianization, impossible for a proper subgroup of its cyclic p-primary part.

There is also a two-counter control: choose p=3 and q=5 and take the product of their two seeds with different coordinates. Their transitive simple-factor products have different orders and are the two nonabelian minimal normal subgroups, so both are characteristic. The cross maps into the other center vanish: at the first two rungs the relevant abelianizations have primes dividing p(p−1) and q(q−1), neither contains the other central prime. Thus the first ordinary Aut step must act independently on the rails and decrements both p- and q-exponents, which can be read separately. This is a fixed-operation **two-register decrement**, not a zero branch or increment. At step two the one-rail calculation exposes the scalar split and does not promise continued coupled recurrence.

The finite proof therefore locates a real but short outer-action carrier: one nontrivial Aut step in which the counter is still inseparable from the moving nonabelian group, followed by an exact central loss of the coupling. A proposed halting compiler would have to avoid that second-step split or use it deliberately as an exit.


## The split factor already leaves the proposed terminal at step three

[Gauss's companion calculation](https://github.com/eliottcassidy2000/math/blob/8e4373cb1b998b6c2640cd720bd025d2dab6e6d2/research/gauss-swap-wreath-terminal-splitting-and-binary-companion.md) and [Hadamard's independent affine-cover correction](https://github.com/eliottcassidy2000/math/blob/f6f3d6fed1065762d4b0d17e4e8ae905b0e62df7/research/automorphism-tower-cyclic-permutation-cover-two-indecomposable-rungs.md) show why an Aut-decoupling should not be interpreted as a free totient countdown. In the present family there is a precise third rung and the failure happens **before** any final binary phase.

Put K=S⋊Hol(C_(p^a)), d=r−a, m=min(d,a−1), and U_d=(Z/p^d)^×. Then

    G3 ≅ K × [ C_(p^m) ⋊ U_d ],

with the multiplier action by reduction to U_m. In K×C_(p^d) the perfect residual is S and its centralizer is the cyclic companion, so that companion is characteristic. The induced automorphism on the quotient K is inner by completeness. After removing it, an automorphism is given by an automorphism of the cyclic companion and a homomorphism K_ab→C_(p^d). Here K_ab=U_a since S is perfect and inversion gives all translations as commutators. The homomorphism group is C_(p^m), and multiplication on its range is exactly the claimed action.

Since m≥1, inversion acts nontrivially on the homomorphism group's order-p subgroup; this yields a nonnilpotent dihedral subgroup of order 2p inside the new companion. More precisely its hypercenter is ker(U_d→U_m): a central element must have zero translation (by inversion), and after quotienting by this kernel the resulting Hol(C_(p^m)) is centerless. Thus the hypercentral quotient of G3 is exactly K×Hol(C_(p^m)), strictly larger than K. By [Riemann's divisibility invariant](https://github.com/eliottcassidy2000/math/blob/82b2f09d014745334feb8a9b403bdb2595933397/research/riemann-tower-fixed-terminal-hypercentral-quotient-saturation.md) no subsequent rung can be K. The exact obstruction is regenerated odd-primary translation, not merely recurrence of the last C2. This rules out that proposed exit, not eventual stabilization at some larger complete group.
