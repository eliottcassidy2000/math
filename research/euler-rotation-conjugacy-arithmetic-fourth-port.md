# The fourth port of the rotating seam: the full power-class ring

The [shifted arithmetic and remainder atlas](../05-knowledge/results/arithmetic_seams_20260921_operations.md) distinguishes a change of origin from an actual new read. The [Berggren tetrahedron](berggren-tetrahedron-child-minors-recover-parent-pythagorean-triangle.md) keeps six signed pair comparisons; the three child minors give the original triangle, whereas a Boolean view hides its separation depth. The group analogue here is to *retain the full power-class map*, including nonunit powers, before reducing to the two center/abelianization shores.

Use the [rotating perfect-core group](automorphism-tower-realize-every-paired-seam-by-finite-perfect-core.md) G with perfect core P, P/Z(P)=S^m, m=p^e, x^(p^T)=z and N=T+e. Put f(a)=[x^a]_G for a∈Z/p^N. Then:

1. **All p^N power classes are distinct**, not just the unit powers.
2. If d=gcd(a,m), the size of f(a) is |S|^(m−d). Thus the entire class-size landscape has just e+1 values, while the named class map retains all p^N exponents.
3. The marked line f(Z/p^N) has a well-defined addition by canonical representatives from the same cyclic subgroup, and an intrinsic power operation f(a)^k=f(ak). Once f(1) is named, the inverse coordinate g=f⁻¹ transports multiplication too: f(a)⊙f(b)=f(g(f(a))g(f(b))). Without that name, a change of generator rescales multiplication but preserves addition and the external power operation. No claim is made that multiplication of arbitrary conjugacy-class representatives is single-valued.

**Proof.** If x^a and x^b are conjugate, the conjugator can be chosen in P because powers of x commute. Projection to G/P gives a≡b mod p^T. The image of the conjugator in S^m is then fixed by rotation by a. It is constant on each of the d rotation cycles. Lift it by using the same representative of S in Q all along each cycle. The resulting element of P commutes with x^a, and the original conjugator differs by a central factor, so also commutes with x^a. Thus a=b. The same argument gives C_P(x^a)/Z(P)≅S^d. Since all cosets of P in G have a representative in ⟨x⟩, the index of the full centralizer is |S|^(m−d).

By the untwisting formula for actual automorphisms, F(x) is P-conjugate to x^v for a unique unit v modulo p^N. Therefore F acts on *every* f(a) by a↦va. Switching the generator to x^w simply changes chart by a↦wa on the entire line. This proves the coordinate-independence assertions.

## The two lower reads and the hidden port

The abelianization mark on the line reads a mod p^T. The permutation of the perfect factors reads a mod p^e. The latter is already determined by the former since e≤T. Class size is also determined at depth e. In consequence, for every a mod p^T these three reads have a joint fiber of **exactly p^e distinct power classes**. The full class map reads the missing high e digits. On the unit orbit that read is exactly the previously constructed exponent character, with no appeal to a new arithmetic operation invented by renaming.

In a marked generator chart the two inverse coordinate maps f,g connect addition, multiplication, and powering:
```
f(a+b)=f(a) ⊕ f(b),  f(ab)=f(a) ⊙ f(b),  f(ak)=[(x^a)^k].
```
The first two use the marked cyclic line; the third makes sense for any conjugacy class and integer k. The change-of-chart ambiguity a↦wa gives f(a)⊙_new f(b)=f(w^(−1)ab) in the old chart. In particular the hidden vertex is the chart/reading operation f with inverse g, not a new intrinsic ring operation without an origin. The exact analogy to the archived Pythagorean packet is *which named comparison survives forgetting*: here even the factor permutation and class sizes together cannot recover the power-class distinction, just as the Boolean child-edge picture cannot recover the signed minors. No identification of the norm relation with the Pythagorean equation is asserted.

This upgrades the current tower input from a unit-exponent character to a marked cyclic line of all powers, with a precise cost for forgetting. The second-step split does not by itself supply a next map on that line or a halting simulation.
