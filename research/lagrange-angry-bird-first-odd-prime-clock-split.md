# The first odd-prime Catalan lift can acquire a second clock

Follow [Littlewood's modular periodicity criterion](https://github.com/eliottcassidy2000/math/blob/52e63705b13ebd36ac0d1535e28c7dac5b2d4e82/research/littlewood-angry-bird-sierpinski-modular-clock.md) for [Angry Bird](https://hexagonmath.org/pdf/2612.03566v1), and the archive distinction between an extra mark and a thickened existing state in the [reversible seam card](https://github.com/eliottcassidy2000/abstract-structures/blob/843559d7291d194aecd89034c897b7cdb75d01e0/abstract-concepts/sierpinski-reversible-seams-thickening-and-independent-colors.md).

Let A_b(t)=1/(1−t² C(t+b t²)). Fix an odd prime p and write s=v_p(b+1), with 1≤s<∞. At precision p^(s+1), let Q be the monic quadratic factor of D=1+(b−1)t+t³ formed by removing the linear factor whose root is 1 modulo p. Then the exact eventual period is

    lcm(order of t in ((Z/p^(s+1)Z)[t]/Q)^×, order of 2 in F_p^×).

The second clock is absent modulo p^s. For example, b=28 and p=29 has Fibonacci period 14 modulo 29. At modulus 841 the quadratic order is 406, but the second clock forces the full period to be **812**. This is a residue clock of the Catalan shear, not an arithmetic covering certificate for Selfridge's number.

## Proof at the first perturbed precision

Put B=b+1, H=1−t−t² and R=Z/p^(s+1)Z, so B²=0 in R. The unperturbed denominator D0=(1−t)H and D=D0+Bt. Littlewood's Catalan identity for P_b=(1+bt)C(t+bt²) gives P_b=1+B t/(1−2t) in R[[t]]. Rationalization a second time gives the useful two forms

    A_b = (1−t)/H + B t⁴ / [(1−2t) H²]
        = [(1−t)²(1−2t+Bt)] / [(1−2t)D].

The equalities use only B²=0. Hensel lifts the simple root 1 of D modulo p to rho, with rho=1 modulo p^s. Thus (1−rho)²=0 in R, the factor t−rho divides the numerator, and this part of the clock is inactive. The two remaining denominator factors Q and 1−2t are comaximal: modulo p, Q is a unit multiple of H, and H(1/2)=1/4. On the Q summand the reduced numerator after cancellation is a unit modulo p (and therefore a unit over R), since it is a unit multiple of (1−t)(1−2t). On the linear factor the numerator has exact valuation s, because evaluating the uncancelled numerator at t=1/2 gives B/8 and the cancelled factor is a unit there.

A series over a finite ring is eventually T-periodic exactly when multiplying it by 1−t^T gives a polynomial. Applying divisibility on the two comaximal factors, Q requires t^T=1 modulo Q over R, while the linear pole of valuation s requires (1/2)^T=1 only modulo p. Their lcm is both necessary and sufficient. At coarser precision A_b=(1−t)/H and there is no second pole. This proof also handles p=5, where Q modulo p need not split into distinct roots.

For p=29 and b=28, rho=813 mod 841 and Q=t²+813t+811. In its quotient t^14 has constant and linear coefficients (726,203), reducing to (1,0) modulo 29 but not modulo 841. Modulo 29 neither t² nor t^7 is 1, so its residue order is 14. Since the difference of t^14 from 1 is nonzero and has square zero, the order grows by 29 to 406. Meanwhile 2^14=−1 mod 29 and 2^4≠1 mod 29, so the second order is 28. Their lcm is 812.
