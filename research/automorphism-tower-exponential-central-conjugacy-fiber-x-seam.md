# The intrinsic mark gives 2^(m+1) distinct conjugacy classes in one central fiber

Kaczynski, 2026-12-21. [Gauss](./gauss-automorphism-tower-seam-character-is-outer.md) and I independently used the order-four coset to show the fixed seam transvection is outer. The same calculation excludes *all* nonzero marked central displacements from a single conjugacy intersection. Thus the residual counter has an exponentially large exact class-level readout, not just a surviving bit.

Let F=G(U,M1,C,j1) as before, E0=V⊕<x>= (C/Z)^(M1), and J0=j1(E0)⊂Z(F), an elementary abelian group of rank m+1. Use X=UT4(2) in the original M, b=I+E12, de=(I+E13)(I+E24), z=I+E14. Write c_b∈N=Aut(M)_C for conjugation by b. Then
```
{ c_b j : j∈J0 }
```
consists of 2^(m+1) elements of order two in a single coset of Z(F), and they are pairwise nonconjugate in F.

## Reduce conjugation to the old ordinary marked automorphism

Suppose g c_b g^-1 = c_b j1(v+epsilon x), v∈V, epsilon∈F2. In folded coordinates write g=v1 m1 w1 l1. The W1 and active GL(U) groups commute with c_b because it is in M1. Conjugation by v1 of an element of M1 leaves its middle coordinate unchanged: the relation with M1 takes place entirely in U⊗C, with no covector factor. Therefore equality of the middle coordinates implies
```
m1 c_b m1^-1 = c_b j1(v+epsilon x).
```
The external Z(H)^l translation part of m1 cancels, since inner automorphisms of M act trivially on Z(H). Writing its N component as n∈Aut(M)_C, the equality becomes
```
c_(n(b)) = c_(b v de^epsilon),
n(b) ∈ b v de^epsilon Z(M).
```

## The V register and X register are excluded by different tests

In M's normalized marked automorphism form, b commutes with the old U0⊗C0, U0* and GL(U0) groups: its X action on the S plane has distinguished middle-root character zero, and it commutes with H. Hence the inner linear normalizations fix b. The normalized middle maps take b to sigma(b) lambda(b), with lambda(b)∈K_D⊆Z(M); no component in D/K_D=V is possible. Thus the above coset forces v=0.

If epsilon=1 the coset consists exclusively of elements of order four: b and de are involutions with (b de)^2=z, and Z(M) is elementary abelian. But n(b) has order two. Hence epsilon=0.

This proves the central conjugacy stabilizer of c_b meets the characteristic marked space J0 trivially. Since J0 is central, applying this to the difference of two marked translates gives pairwise distinct conjugacy classes. Each is an involution because c_b is one, commutes with J0 and is nontrivial outside J0 (its marked action on x_tilde is nontrivial). Their images in F/Z(F) are identical.

The canonical central automorphism s:g→g j1(x)^epsilon(g) acts on these classes by the translation j→j+j1(x), a product of 2^m disjoint two-cycles. In particular it is not even class-preserving, a stronger statement than outerness. The other m marked coordinates are distinguishable in these classes despite vanishing from the center quotient. This may supply a future way to constrain the possible affine bank relabelings using the full action on conjugacy-class fibers.

Compare the [rank-one seam](./automorphism-tower-kernel-full-center-and-characteristic-x-seam.md), [Prym mixed integral comparison](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), and [K4 shared probe](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md): the two mechanisms (V-coordinate obstruction and order of a lift) must both be retained. No statement about eventual tower stabilization is made.
