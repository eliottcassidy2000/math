# A marked class can lift for every cyclic perspective but not for the group

Extend [Hadamard’s single-permutation invariant-lift calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/88abc4e01c91a3b9084dab90aa3d3e3b3cf32f25/sources/balanced-cut-fixed-class-exact-lift-obstruction.md) on the [balanced-cut lattice](https://github.com/eliottcassidy2000/math/blob/9906f877254ea8aaffc6b2e3a6cfcf4132df6786/research/pollock-balanced-cuts-hide-first-zero-at-any-even-length.md) from one permutation to an arbitrary permutation group G. The new obstruction is not detected by increasing the precision of one isolated quotient: even **every cyclic subgroup** can give a fixed integral lift while the full group has none. The first example has eight named slots and uses the literal Klein four-group of the XOR square.

Let N=2r, A the sum-zero integer lattice, and Q=E/<1>, with E the even-parity vectors in F₂^N. The reduction A→Q is the quotient of the balanced-cut comparison. Let ℓ_i be sizes of the G-orbits, δ=gcd_i ℓ_i, and H_i stabilizers of one point in each orbit. Define
```text
X = {ε∈Hom(G,F₂): ε|H_i=0 for every i}.
```
Then the cokernel of the fixed-lift map A^G→Q^G has dimension
```text
[all ℓ_i even and N/δ even] + [r even]·dim X.
```
Moreover, its subgroup invisible to restrictions to **every cyclic subgroup** has dimension at most one. It has dimension one exactly when the first bracket is one and for every g∈G the gcd δ_g of the cycle lengths of g has strictly smaller 2-adic valuation than δ.

## Simultaneous fixed classes

For a fixed class choose an even representative x. For each g, gx+x=ε(g)1; this is a character independent of the choice between x and its complement. Any point stabilizer must kill ε. Conversely if ε kills all stabilizers, one can assign a starting bit to each G-orbit and transport it using ε. A nonzero ε gives half ones on each orbit, because its kernel has index two and the stabilizer lies inside the kernel. So a nonzero ε can occur in Q^G exactly when r is even. This gives the twist summand X then, and zero otherwise. A G-fixed integral representative always has zero twist.

In the zero-twist sector write b_i for the bit on the i-th orbit. Parity requires sum ℓ_i b_i=0 mod2. A fixed integral lift requires a choice of integers z_i≡b_i mod2 with sum ℓ_i z_i=0. By Bézout that is equivalent to
```text
P_G(b) = sum_i (ℓ_i/δ)b_i = 0 mod2.
```
If an orbit length is odd, that condition is just original parity. If all lengths are even, it is a new nonzero linear functional, since at least one normalized length is odd. Complement flips it exactly when N/δ is odd; in that case choose the complementary representative and there is no obstruction. This proves the dimension assertion via the exact sequence from the zero-twist quotient to the character group. No canonical splitting is needed.

## Why all separate cyclic lifts can still miss one bit

A nonzero twist is seen by some g with ε(g)=1, so any invisible obstruction is in the zero-twist sector. Now fix g. Each g-cycle lies inside a G-orbit, with the same bit b_i throughout; in the cyclic normalized parity calculation the lengths of those cycles sum to ℓ_i. Thus δ_g divides δ and the normalized parity satisfies
```text
P_<g>(b) = (δ/δ_g) P_G(b)  mod2.
```
If v₂(δ_g)<v₂(δ), this forgets the entire bit, and restriction lifts. If the valuations agree and P_G is an actual obstruction, all cycle lengths are even and N/δ_g is even, so the functional descends and the cyclic test sees the bit. The ratio formula proves the asserted criterion.

## Smallest witness is eight

Take G=C₂² on four two-point orbits, through the three nonzero linear characters and then a repeated copy of the first one. The G-orbit sizes are (2,2,2,2), hence δ=2 and N/δ=4. Pick x to be 1 on one orbit and 0 on the others. It has P_G=1, so no integral vector fixed by the full group can lift its class. But every g has a fixed point, since among the three characters at least one vanishes on g, so δ_g is odd. Every cyclic subgroup lifts; in fact all proper subgroups do. In this example the separate lifts may be chosen by using a fixed slot to absorb the total 2, which is not a move available in the common fixed frame.

For N=2 and N=6 no all-even orbit partition has N/δ even. At N=4 the only candidate is (2,2). Two nonzero characters to F₂ always admit an element with both values 1 (if they agree choose one nontrivial value; otherwise their joint map is surjective). That element has δ_g=2 and detects the bit. Thus eight is the minimum, not just a demonstration. A noncyclic group is necessary, so order four is also minimal.

This is a finite fixed-lift obstruction, not a claim that G is an arithmetic Frobenius group. It provides an explicit case where **all single-perspective comparison checks pass, but the common marked integral representative fails**. Related exact models: [persistent vs transient Markov seam](https://github.com/eliottcassidy2000/math/commit/6ce6f673ced5304e4689f481c4368591c0f6a46d), [K4 multiquadratic Artin lattice](https://github.com/eliottcassidy2000/math/commit/77bd0a57b450b950b1d88f2fcff0908f847a4b96), and [six labels viewed across ten cuts](https://github.com/eliottcassidy2000/math/blob/7b0b6ebc555f8e3bd496be4146d6d80d9f694fae/research/pollock-ten-sign-axes-first-six-slot-balance-threshold.md).
