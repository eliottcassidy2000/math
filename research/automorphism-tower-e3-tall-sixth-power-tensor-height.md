# The characteristic power receipt extends to every tall e=3 height, including T=6

Continue the [T=5 invariant power tensor](automorphism-tower-e3-T5-sixth-center-canonical-power-tensor.md) and Shannon's [long inverse-seam bound](shannon-tall-e3-sixth-center-intrinsic-height.md). Let p≥5,e=3,T≥5,a=T−2. Fifth group is C_p×B, with ZB=C_(p^(a−2))×C_p² and entire center mapping to zero in B_ab/p. Then the sixth center contains a cyclic subgroup of exact order
```
p                         T=5,
p^(T−5)                   T≥6.
```
Thus T=6 is still not centerless, and the earlier inverse-seam lower bound p^(T−6) for T≥7 improves by one digit, using the intrinsic p-core rather than just its center-to-abelianization diagram.

## Extend the canonical power receipt before adding the companion
Write B=J×B₀, B₀=A₀×D as in the preceding calculation. Let P=O_p(B₀). Its class-two structure, now with arbitrary a≥3, is still explicit. In H=Aut K the principal A block, upper b, lower c (divisible p^(a−1)) and principal d generate the p-core; all mixed commutators are upper p b or scalar 1+p^(a−1), central of exponent p. In M' the two long W source modules have order p² (embedded in p^(a−2)W), and their commutators with d give their top digits. For a≥4 the b action on these long W modules is actually zero because the input is divisible by p². The remaining pV modules are fixed by the p-core. Thus all commutators in P are central of exponent p.

Taking pth powers of each of the indicated generators (and the class-two product formula) shows exactly
```
P^p = Z(B) ⊕ [B₀,P^p].
```
The first summand consists of the full principal scalar subgroup d≡1 mod p² (length a−2) and the two long-source top digits. The second consists of the two natural upper-vector p-planes from A₀ and the upper b of H, both moved invertibly by tame inversion. Therefore h₀(x)=projection(x^p) onto Z(B), for x∈P, is intrinsic under every automorphism of B₀ and a homomorphism. The image of P in B₀_ab contains its whole p-primary part (the quotient by P has p'-abelianization). The power read descends to that abelianization: the d-character is read modulo p^(a−1), and raising d to the pth power kills its omitted last digit; the two M' long source coordinates are read modulo p and their top digits are exactly their pth powers. The upper-vector planes are projected out. Call the resulting intrinsic map h:B₀_ab,p→Z(B). In particular h∘i acts as multiplication by p on Z(B): it raises the scalar to the pth power, and kills both order-p coordinates.

## Coupling to the original J: an extra digit charge, not a lost map
The original simple core I of J is characteristic in B and B₀=C_B(I) is characteristic. Any automorphism of B sends J into C_B(B₀)=J×Z(B); the center component factors through J_ab, whose p-primary exponent is p². So its displacement is killed by p², not necessarily by p. This is why simply extending h by zero across the original companion is not in general equivariant.

For T=5 the center exponent is just p, and h∘i=p=0. Hence extending h by zero on J is equivariant, as established previously. For T≥6 instead extend **p h** by zero on J to a map H:B_ab,p→Z(B). It remains intrinsic: any displacement of J into the center has order at most p², and H applied to that displacement equals p² times it, zero. The restriction to characteristic B₀ is equivariant. This explicit correction retains the maximum useful power receipt while neutralizing the possible cross-source shear.

The central correction β(b)=b H(b) is an automorphism, since it induces identity on B/Z(B) and acts on Z(B) by the unit 1+p² (for T=5 use h and unit 1+p). It belongs to Z(Aut B) by equivariance, and fixes Z(B)[p] pointwise. Thus it passes precisely the criterion for belonging to the center of Aut(C_p×B) in Shannon's two-shore theorem.

For T≥6 its exact order is visible already on the principal d generator of order p^(a−1) in the original carry: β sends that d to d^(1+p²). This has order p^(a−3)=p^(T−5) by lifting the exponent. On all B the H values have that same maximum length, and the geometric power sum valuation gives the same upper bound. For T=5 the analogous order is p (also follows from the elementary stem tensor). Thus the shorter mixed case T=6 and all taller cases now have a certified nonzero sixth center.

## Structural use
This is the original one-marked-lift principle: the canonical p-core projection reads a taller height than the inverse seam, but the J comparison requires one extra p correction to eliminate its hidden displacement. Ferrers/Zeckendorf splitting, the Pythagorean fourth read, and the Recamán first-hit clock now combine into an actual equivariant power correction. No claim that the whole sixth center or first complete rung has been computed on T≥5 follows.
