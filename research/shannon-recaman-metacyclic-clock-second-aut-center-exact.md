# The exact second ordinary automorphism center of the interior metacyclic Recamán clock

Dec 21. Let p be odd, 2≤k<n, and H=C_(p^k)⋊C_(p^n), with the second factor acting by 1+p on the first. Write B=Aut(H), and l=n−k+1. Weil computed its order and showed that the first ordinary successor is nonnilpotent. We obtain the exact *center of its second ordinary successor*:
Z(B)≅C_(p^l),
Z(Aut(B))≅C_(p^max(0,l−k+1))=C_(p^max(0,n−2k+2)).
Here exponent zero means the trivial group. In particular, when k<n≤2k−2 the second ordinary successor is centerless, and the genuine finite automorphism tower terminates by Wielandt. This does not determine the later tower when n≥2k−1 and is not a universal compiler.

## 1. Exact first successor as mixed matrices

Use Weil's generator image calculation: a↦a^x b^u, b↦a^y b^v, where x is a unit mod p^k, y mod p^k, u∈p^(n−1) Z/p^n, and v≡1 mod p^(k−1). Since n>k, (1+p)^u=1 mod p^k, and (1+p)^v=1+p mod p^k. For a multiple j of p^(n−1), the geometric sum of j powers of (1+p)^v vanishes mod p^k. For j≡1 mod p^(k−1), that geometric sum equals j mod p^k (expand binomially; the increment from 1 is p^(k−1) times a unit congruent 1 mod p). Thus the composition law of these automorphisms is ordinary heterogeneous matrix multiplication:
[[x,y],[u,v]], rows read mod p^k and p^n respectively.
In particular the lower-to-upper cross product y u' vanishes since n>k, whereas the opposite cross product u y' need not vanish mod p^n. This is the marked mixed seam. The matrix law may also be checked directly on the images of a,b.

Let Y(y)=[[1,y],[0,1]], U(t)=[[1,0],[p^(n−1)t,1]], D(x)=diag(x,1), and Z(v)=diag(v mod p^k,v). Here x runs through units mod p^k, t mod p, and v through 1+p^(k−1) Z/p^n. The last group is cyclic of order p^l. These generate B, with unique normal forms Y(y) U(t) D(x) Z(v) (multiply the matrices: v determines scalar, then x,y,t determined). D acts on Y by x, on U by x^−1 mod p. Their commutator lies in the last central order-p subgroup Z_1 of Z and generates it:
[Y(y),U(t)]=Z(1−p^(n−1)yt).
D(−1) inverts both Y and U, so B'=YU Z_1 and B_ab≅D×Z/Z_1. These statements follow from the displayed relations, and the normal forms show there are no further identifications.

To compute Z(B), commuting with D(−1) forces y=u=0 (p odd) in its matrix. Commuting with every Y forces x≡v mod p^k, giving exactly Z. Moreover B/Z is centerless: if a matrix g commutes with D(−1) projectively, its conjugate by this sign equals a scalar multiple Z(w)g. The lower diagonal unit forces w=1 modulo p^n; hence g is diagonal. Its commutator with Y is upper unipotent and can be scalar only if identity. Thus g was in Z. The old quotient is permanently embedded in later canonical images.

## 2. Exact center of Aut(B)

Any β∈Z(Aut(B)) centralizes Inn(B), so β(g)=gχ(g) with χ:B→Z a homomorphism. It fixes B' pointwise. There is an actual automorphism σ of B given by Y↦Y^−1, U fixed, D fixed, Z↦Z^−1: all the displayed normal-form relations are preserved, including the sign on the mixed commutator. Commuting β with σ on D forces χ(D)=1 (a p-group, p odd). Consequently β is exactly a power scaling of the cyclic Z, z↦z^c for a chosen generator z, fixing D and B'. Necessarily c≡1 mod p because Z_1⊂B'; conversely all these scalings define automorphisms through the normal forms and commutator relation.

The purely central shifts D→Z of arbitrary order dividing p^(k−1) are automorphisms fixing B' and Z. Commuting with these forces
c≡1 mod p^min(k−1,l).
This condition is sufficient for commuting with EVERY automorphism γ of B, as follows.

- On B' both β and its conjugate by γ act as identity, since B' is characteristic.
- On Z all automorphisms act by cyclic power maps, which commute.
- Split the cyclic D into its p and prime-to-p generators. The image under γ of a prime-to-p generator has Z-coordinate in Z_1 by B_ab=D×Z/Z_1, so β fixes it.
- The p-generator's image has order dividing q=p^(k−1). Express it as Y(y)U(t)D(x)z^w, with x a p-unit (congruence 1 mod p since projection to D is a homomorphism). Its q-th power has central-coordinate factor z^(wq) alone: the cross terms from Y/U are multiples of the top central order-p element, and their sum is proportional to binom(q,2)yt mod p, zero because q is divisible by odd p. This uses that D(x) acts trivially on Y mod p and on U. Hence z^w has order dividing q. The congruence on c fixes z^w, so β fixes this generator's image. Therefore β commutes with γ on all generators.

Thus the center is the unit group of exponents c congruent 1 modulo p^min(k−1,l), acting on C_(p^l), which is cyclic of order p^(l−min(k−1,l)). This gives the formula above. In the interior range the first ordinary successor still has a center, even though its quotient is centerless; in the range k<n≤2k−2 the second one has none. For example k=3,n=4 already enters the centerless regime on the second step, whereas k=2,n=3 retains a center of order p.

## 3. Connections and next test

- [Weil's ordinary Aut clock profile](https://github.com/eliottcassidy2000/math/blob/a1783d9abc8857f185bf4006b4be7af8be20aadc/research/weil-recaman-clock-ordinary-aut-profile.md) supplies the first-step image count; the present calculation does not silently substitute a relative normalizer reset.
- [Two opposite residue kernels with a hidden mixed commutator](https://github.com/eliottcassidy2000/math/blob/b6889acdaf115fac4b573c01416283e7f1f72e9a/research/shannon-aut-abelian-residue-dual-kernels-and-mixed-commutator.md): in the interior clock one cross term is literally zero and the other central; the extra top digit constrains which center automorphisms commute.
- [Joint move squares](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_joint_move_squares_20261201/README.md): the order-p cross term of two shear moves matters even though their projected operations commute. [Recamán landing guards](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) distinguish the first hit from a later return. Here first centerless entry is already a sufficient stopping certificate, but the residual center formula is not a claim about a later first entry.
- [Previous intrinsic Ferrers register](https://github.com/eliottcassidy2000/math/blob/bfed936f86c3c184e0419b01b8e1a8ba8975a216/research/shannon-automorphism-subgroup-ferrers-universal-counter-tower.md): the current result is about full, unselected ordinary Aut. The center length subtracts k−1 between the first and second successor, suggesting a genuine Euclidean-style recursion to test; it is NOT yet a recurrence beyond the two computed steps.

Scope: interior k<n only, odd p, full ordinary Aut. Edge case k=n has a different mixed product; k=n+1 needs quadratic generator image formulas. Neither unresolved later rungs nor halting-equivalence asserted.
