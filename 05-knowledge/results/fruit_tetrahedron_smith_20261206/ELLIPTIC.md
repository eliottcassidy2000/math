# The elliptic curves meet as a method, not an isogeny

Bremner–MacLeod's fruit curve at N=4 is

    E_F: y² = x(x²+109x+224).

The [previous repository note](../session97_overnight_arithmetic_carriers_20261029/fractions/README.md) already identified the cyclic-coordinate quotient as a literal degree-three isogeny. Its target has a square-discriminant coordinate, and recovering a fruit triple requires a rational cubic splitting witness, not just the discriminant sign. The [prior return-at-absolute-height comparison](../chanpak_prime_parity_inverse_20261122/FRUIT-INVERSE.md) already retains the inverse phase and real size. In this run, computing 9(-4,28) reproduces the three positive 79-, 80-, and 81-digit integers. We checked them in the original cubic, not only on the quotient.

Compare the [two old (1,25,49) magic-square pin gates](../smith_magic_two_sheet_20261206/PINNED.md),

    E_A: y²=x(x+39)(x+150),
    E_D: y²=x(x+51)(x+4851).

All three curves are elliptic. But **neither magic gate is isogenous to the fruit curve even over an algebraic closure**. For y²=x³+A x²+B x, the Weierstrass invariants are

    c₄=16(A²−3B),
    Δ=16 B²(A²−4B),   j=c₄³/Δ.

For fruit, Δ=2^14·5·7²·13³, and c₄ is a unit at both 7 and 13. Thus the j-invariant has negative valuation at both primes. For E_A its displayed equation has good reduction at 7, since 39,150,150−39 are all units there. For E_D its displayed equation has good reduction at 13, since 51,4851,4851−51 are all units there. An elliptic curve with negative j-valuation has no potentially good reduction at that prime; potentially good reduction is invariant under isogeny by [Serre–Tate](https://annals.math.princeton.edu/1968/88-3/p05), using Tate modules up to rational isomorphism. Any alleged geometric isogeny is defined over a finite number field and gives a local isogeny after completion, where the signs of the valuations have not changed.

So the arithmetic idea to transfer is **how to keep the lift condition after taking a quotient**, not a point or a Mordell–Weil generator from fruit. Fruit loses the ordered-root lift through a degree-three isogeny. The pinned square norm gate loses three named squareclasses and has a two-torsion quotient. At an ordinary Smith return, discarding the fourth signed edge likewise loses the cancellation; there the repair is explicit in the wiring. None of these is an equation identifying the two Diophantine problems, and none proves or disproves the magic square or Chan–Pak conjectures.
