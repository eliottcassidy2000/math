# A unit-circle-free factor can force a constant gap even in a Salem motif

[Hadamard's off-circle theorem](https://github.com/eliottcassidy2000/math/commit/367b3370e63d15d2da9c803c3afefc617fb74538) and [Euler's conjugate argument for irrational unit roots](https://github.com/eliottcassidy2000/abstract-structures/commit/3dc71923e56588270cf9bfd9118628b6f5e332a4) give matching drift rates on divisible levels. At a nondivisible level, retain only the unit-circle-free factor for the lower-bound readout. The rest of the spectrum, including irrational unit roots, need not be inverted.

## The factor extraction bound

Let B be a binary inverse motif, h=B(1), and let H be **any** integral monic divisor of B with no unit-circle roots. Let g_H=H(1)>0, and let K be the Laurent coefficient sequence of 1/H in its annulus containing the unit circle. This sequence is exponentially summable. For every multiplicity m and every nonnegative integer periodic cover x of level m,
```
mean(x)−m/h ≥ dist(m/g_H, Z)/(h · ||K||₁).
```
In particular, H(1)∤m forces a uniform positive gap on those levels, even if other factors of B have noncyclotomic unit roots. The best divisibility screen of this form uses the product of all irreducible factors with no unit-circle roots, with multiplicity. For a shared schedule of equal-weight motifs, the condition for avoiding these bounds holds simultaneously for each motif; in particular m must be divisible by the lcm of these separate H(1) values.

**Proof.** Let S denote the cyclic shift and s=B(S)x−m≥0. The filtered read u=(B/H)(S)x is an integer vector, though it need not itself be nonnegative. From H(S)(u−m/g_H)=s obtain u−m/g_H=K(S)s. Absolute summability makes the convolution legitimate on any period, and averaging absolute values gives mean|u−m/g_H|≤||K||₁ mean(s). Each term on the left is at least the indicated distance. The slack mean is h times the excess mark density. This argument works period by period, or with a periodic optimal schedule obtained from the finite multicover automaton. It is an extraction test, not inversion of the full motif. A constant cover gives the universal upper bound of one extra mark per site.

## A class with all three regimes despite noncyclotomic unit roots

Factor B=D H R, where D is the full cyclotomic factor, H has all irreducible factors without unit-circle roots, and R has the remaining noncyclotomic factors. If R(1)=1, then (B/D)(1)=g_H, so the new constant lower bound covers **all** the previously nondivisible residues in this class. When g_H divides m the existing cyclotomic depth test and matching constructions apply. In particular such a motif can have exact coverage on one infinite progression, power-law excess on another, and uniform positive gap on a third, without satisfying the original hypothesis of no irrational unit roots.

An explicit binary example is constructed as follows:
```
F(z) = sum(z^a : a in {0,1,2,3,4,5,6,7,9,12,13,14}) = (1+z)^2 H0(z),
H0 coefficient list (ascending) = [1,-1,2,-2,3,-3,4,-4,4,-3,2,-1,1],
A(z) = 1+z+z^5+z^8+z^12+z^13 = (1+z)(1+z+z²) L(−z),
B(z) = A(z) F(z^15),
```
where L is the [Lehmer Salem polynomial of McKee and Smyth's primary construction](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/7AFB057DDBC7802372188D9ACEB25D6C/S0008414X0000910Xa.pdf/salem-numbers-and-pisot-numbers-via-interlacing.pdf#page=8). The two displayed polynomial factorizations are exact. To certify H0 has no circle root, reduce H0 and its reversed polynomial mod 101; their Euclidean gcd is constant (last nonzero remainder 27 with nonmonic normalization). This implies rational coprimality as both are monic, and any circle root would also be a root of the reverse via conjugation. Products in B do not collide since the degree of A is 13. The Lehmer sign-change factor supplies noncyclotomic unit-circle roots and has value one at one. The hyperbolic factor H=H0(z^15) has value three, and h=72. The Laurent inverse norm for H0(z^15) is exactly the norm for H0, as substitution only stretches its support.

The cyclotomic factor is D=Φ₂ Φ₃(1+z^15)². Its distinct prime-power factors are Φ₂ and Φ₃, with Φ₂ eventually of multiplicity three but Φ₃ of multiplicity one. Thus D_1(1)=6, D_2(1)=12, D_3(1)=24. Consequently:
* m not divisible by 3: excess is Θ(1).
* m≡3 or 9 mod 12: excess is Θ(m^(-1/2)).
* m≡6 mod 12: excess is Θ(m^(-1)).
* m divisible by 12: exact zero excess for all sufficiently large such m, by [the integral exact-cover modulus](https://github.com/eliottcassidy2000/math/commit/d617b48baa993f8b45193dbe522bb772754d4013).

This leaves genuinely nondivisible residues for **R(1)>1** with H(1) dividing m open. The proof does not separate all Salem obstructions. As with the other binary motifs, take T>2deg B with B dividing 1+z^T in F₂ and use the quotient as a fixed stencil.

Archive draws: [antiperiodic gate-area tail rates](https://github.com/eliottcassidy2000/math/commit/827a07b19c6cb054e530155bf1a757a132979898) suggested separating a stable component from the scaling response; [Pell-parameter descent](https://github.com/eliottcassidy2000/math/commit/6d34fcf11349da01304c1f96fc02d286693e1165) suggested filtering before a divisibility test; the [9/27-phase ternary-board cut census](https://github.com/eliottcassidy2000/math/commit/ed715cb1f8c375b84a6898e88aae29588b617c4d) suggested reusing a fixed local test across several compatible precisions. The decisive step here is the absolute norm of the *extracted* inverse, not an assertion about prime gaps.
