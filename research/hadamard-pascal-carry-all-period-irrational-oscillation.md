# Oscillatory carry parity never locks to a rational phase

Extend the [two-digit phase result](https://github.com/eliottcassidy2000/math/blob/e1bfc174b43f2860f528d6597c47c7acee736083/research/erdos-gilbreath-two-digit-parity-jordan-classification.md) to a repeating block of **any even length 2r in any integer base q≥2**. If its two transfer eigenvalues are nonreal, their angle is irrational in units of π. Thus the signed endpoint bias takes both signs infinitely often and never settles into a periodic phase pattern. This does not rule out real repeated roots, including the [prime-base period-six resonance](https://github.com/eliottcassidy2000/math/blob/5effb85bbbdc0f608e9271a470f69f13925b1d4e/research/weil-gilbreath-prime-base-first-negative-carry-resonance.md).

Use that note's common conjugation to K(t)=[[t,q],[1,0]], t=2d+1−q. Let L be the product over the block. Its determinant is q^(2r), so a rational angle with nonreal eigenvalues would make tr(L)/q^r a rational algebraic integer strictly between −2 and 2: it would be −1, 0 or 1.

- In even base, K(t) has t odd, and reducing the product modulo 2 gives trace 1. All three candidate traces are even, impossible.
- In odd base, write K(t)=K(0)+tE, E=e_1e_1^T, where t is even. Modulo 4 all terms with at least two t vanish. By cyclicity each linear term is a multiple of tr(E K(0)^(2r−1))=0, because K(0)^2=qI and K(0) has zero diagonal. Thus tr L≡2q^r≡2 mod 4, whereas the three candidate traces are odd or zero modulo 4. Again impossible.

Cayley–Hamilton makes the signed count at m repetitions equal to q^(rm) times cos(mθ)+B sin(mθ) (its initial endpoint coefficient is one). Irrational rotation then yields the two signs infinitely often.

## Odd periods and the first exactly equal decay rates

An odd-length block has negative determinant, so its two roots are real with opposite signs. They have equal magnitudes exactly when the trace vanishes. In even base this is impossible by the same trace parity. In odd prime base, the product modulo q has trace equal to the product of centered digits modulo q. So at least one digit must be exactly middle for every such tie.

For a three-digit odd-prime block the trace is t_1t_2t_3+q(t_1+t_2+t_3). Hence equality occurs precisely for a middle digit together with two complementary digits, in any order. There are 3(q−1)+1 ordered blocks including the all-middle word. At a tie L²=q³I, so even repetitions forget the phase exactly, not approximately. No repeated root is implied.

[Checks across 219,423 blocks in bases 2–7](https://github.com/eliottcassidy2000/math/blob/f6af643964d741adea17ef38e4d709fd95cc0f33/research/hadamard-carry-period-irrational-phase-check.js). These are formal Pascal carry clocks, not laws about prime behavior.
