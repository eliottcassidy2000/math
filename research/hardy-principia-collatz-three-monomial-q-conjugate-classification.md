# Exactly which positive Collatz seeds have a three-monomial q-conjugate?

Use [Principia's SK-QPOLY route](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#q-series-conjugacy-and-polynomiality) and [Monks's q-analogs, v5](https://arxiv.org/abs/2508.10153). This is a classification in one sparse sector, not a proof that arbitrary integer seeds give polynomials. Principia was used read-only.

Let b_t be the shortcut Collatz parity of a positive integer x at time t, starting at t=0. The parity-preserving conjugacy to Monks's map T_(1,1+q²) is
```
H(x)=(1+q²) Σ_(t≥0) b_t q^t.
```
Indeed its dynamical relation is H=q·H(Tx)+(1+q²)b_0, by the two defining branches. In particular the support consists precisely of mismatches of b_t with b_(t−2), taking negative-index bits to be zero. If H is a polynomial for a positive x, its parity tail is 2-periodic. A full period with zero odd inputs collapses to zero and one with two odd inputs has the unique 2-adic fixed starting value −1, from the affine iterate; neither is a positive integer. The other two tails lead to the cycle 1↔2. Thus the coefficient sums on the two parity shores are different, and the total number of monomials must be odd. Also H(2x)=qH(x).

**Classification.** One-monomial seeds are exactly powers of two. Three-monomial seeds are powers of two times the odd seeds
```
x = 1 + 4^j (2^l−1)/3^j,   j≥1, l a positive multiple of 2·3^(j−1).
H(x)= 1 + q^(2j) + q^(2j+l) .
```
For an odd seed write the support as {0,a,b} with 0<a<b. At time b−1 the parity tail starts. If b_b=0, the cycle state at b−1 is 1 and the input at b−2 is odd (because the final mismatch is at b). But the odd shortcut preimage of 1 is 1/3, not an integer. Thus b_b=1, which from the three support positions forces a even. Before a the word is alternating 10, and from a through b−1 it is zero. Write a=2j and l=b−2j. At time 2j the state is 2^l. The map of each 10 block is x↦(3x+1)/4, with fixed point 1, yielding the displayed x. The residue requirement 3^j | 2^l−1 is equivalent to the stated order condition: l must be even and v₃(4^(l/2)−1)=1+v₃(l/2). Conversely this integrality makes the successive even-time states congruent to 1 modulo 4 until time 2j, exactly realizing the alternating block and then the all-even cooling run. The final support is therefore as stated.

**Count and crossing.** Odd three-monomial seeds up to X number (3/4)log₂X+O(log log X). At fixed j the bound on l is log₂(1+(X−1)(3/4)^j); count its positive multiples of 2·3^(j−1). Only O(log log X) j can contribute, the geometric tail contributes O(1), and the sum of the reciprocal spacings is 3/4. Even multiples by powers of two give (3/8)(log₂X)²+O(log X log log X) overall. Every odd three-monomial seed >1 drops below itself at the *second* shortcut step, because its first two bits are 10 and (3x+1)/4<x. So three monomials can have unbounded degree without encoding any strict-ascent barrier.

Exact replay checked all 100,000 odd seeds through 200,000; the ten three-monomial seeds were 5,21,85,113,341,1365,5461,7281,21845,87381. The classification itself uses no search.

## Three archive transfers, plus an independent comparison

1. [The old 63/341 horizon audit](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/collatz_guards_20260921_synthesis.md): 341 reappears exactly as the j=1,l=8 repunit branch 11111 in base four, with H=1+q²+q^10. This explains one marked appearance without reviving the refuted universal bottleneck.
2. [Permanent versus temporary Kummer ghosts](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33) suggests explicitly checking the integral lift rather than rational solvability. Here every candidate word gives a rational backward seed, and the exact power-of-three order test decides which of this sparse sector actually lifts to a positive integer.
3. [The simplex-convolution audit](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/collatz_mod6_20260917_scaffolding_audit.md) gives the shared Pascal operation: the factor 1+q² is (1+q)² in characteristic two. The coefficient support really is a two-step difference stencil, not a metaphor borrowed from a prime-gap array.
4. [Euclid's three-block first-crossing test](https://github.com/eliottcassidy2000/math/blob/a5432d7868194da296aba46ea418e3a9cbc167ed/research/euclid-principia-collatz-three-block-first-crossing.md) distinguishes an endpoint read from first drop. The sparse q-word makes the same distinction in a different model: its final mismatch can be arbitrarily late but the first strict drop is always the second step.

No time-independent sparsity bound is asserted for general positive seeds. The first sector with enough toggles to support more complicated prefixes is weight five, and polynomiality itself remains the open gate.
