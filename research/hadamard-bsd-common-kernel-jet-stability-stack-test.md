# An exact common-kernel stability check for the jet clock

[The named-source period example](https://github.com/eliottcassidy2000/abstract-structures/blob/988811eb3119d87f3e03fcf73c3bb9d7440f29a8/abstract-concepts/bsd-ordinary-named-source-period-budget.md) shows that restriction may change the period if the ambient returning unit does not preserve the common kernel. The following strengthens [the stacked jet audit](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md). Let G be the stack of the named tests on one free intrinsic source modulo q^D, and let T be the nilpotent jet operator on that same source (dual shift in the dual convention).

Then **T preserves ker G exactly if stacking GT underneath G does not increase Smith image length**:
```
S_D([G;GT]) − S_D(G) = length((GT)(ker G)).
```
Projection onto im G proves the identity. Equivalently GT=C G for some matrix C modulo q^D. For this implication put G in Smith form: if a row of GT vanishes on ker G, its pivot entry is divisible by the pivot's power (truncated at D), and its free entries vanish. This is stronger than comparing separate Smith spectra of G and GT.

When the test passes, any returning unit of the form U=1+T H(T), with H integral, preserves ker G exactly: it and its inverse are polynomials in T, the inverse by the finite geometric series. No bound that pays once for each shortening is needed for this stability test. Conversely for a *particular* returning unit, testing [G;GU] gives its own exact condition; the shift test is sufficient for all normalized return units, not necessary for a single return.

In the ordinary divisor model with a common primal jet algebra A=R/(q^D)[g]/(g^t), the joint dual kernel of multiplications by divisor elements h_i is the annihilator of Σ h_i A. This sum is an ideal, so multiplication by g on the dual preserves the annihilator automatically. That argument fails if the tests use different endpoint lattices or only agree with ordinary divisors after different quotient comparisons. In that case the named stack on the actual common source, along with its intrinsic endpoint embedding, must still be constructed. The statement is a finite diagnostic, not verification of the paper's transfer.