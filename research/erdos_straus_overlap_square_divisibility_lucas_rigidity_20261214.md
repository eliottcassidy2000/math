# The overlap-square criterion forces the Lucas lane without a large-prime assumption

Let m≥4, D=mY−1, L=lcm(mv−1:1≤v<Y) (empty lcm=1), and g=gcd(D,L). In the fixed +1 full-prefix class, call a terminal *compatible* if coprime positive a,c satisfy ac|Y and g|a+c, as in the [exact CRT criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md).

**Theorem.** Among all terminal moduli with **D | g²**, the compatible ones are exactly m=5 and D=q² where q>5 is a prime even-index Lucas number. In every such terminal g=q and the compatible pair is unique up to order. There is no cutoff on D, no assumption of one fresh prime power at the start, and no assumed equality ac=Y or a+c=√D. This exact result in the fixed prefix does not assert infinitely many Lucas primes or settle Erdős–Straus.

## Descent on the square of the overlap, not on a chosen prime

Write Y=h ac. Because g|a+c, the overlap condition D|g² makes T=(a+c)²/D a positive integer. In fact the proof of the following reduction only requires D|(a+c)² for the candidate pair. The equation D=m h ac−1 gives
```
              a²+c²+T=(m h T−2)ac.
```
Fix m,h,T and descend on sorted positive solutions by replacing c by the other Vieta root (a²+T)/c. It is a positive integer because the coefficient m h T−2 is integral. The sum decreases whenever that root is less than a. At a reduced pair both roots are ≥a, so evaluating the quadratic at a gives (m h T−4)a²≤T, implying (m h−1)T≤4. Therefore T=h=1 and m=4 or 5. The first gives (a−c)²+1=0. The second gives a²+c²+1=3ac and its single ray from (1,1); the reduced pair has a=1, and the only possible c are 1 and 2. Consequently a,c are the odd-index neighboring Fibonacci numbers with sum Q=L_j at a positive even index j, and D=Q². As Q is now fixed by D, increasing Lucas values give uniqueness.

The inputs g|Q and Q²|g² together give **g=Q**. This equality is stronger than just finding a compatible Fibonacci pair with a growing prime square, as in the [large-base Vieta reduction](https://github.com/eliottcassidy2000/math/blob/c5e93df5cb33c3af6b7fb58501d0cd8a0527471e/research/erdos_straus_full_prefix_fresh_squares_vieta_complete_classification_20261214.md), or the [independent square-lane result](https://github.com/eliottcassidy2000/math/blob/8568168a06ab1c20cd2e3edf8fb7637ccd780aa2/research/erdos_straus_fresh_square_complete_lucas_descent_20261214.md). For example Q=18 is Lucas and D=324, but g=108, so the physical pair cannot close the prefix.

## Why the Lucas sum cannot be composite here

Since g=Q<D, some exact prime power q^(2e) in D=Q² does not divide L. The cofactor s=D/q^(2e) is a square and is the least positive multiplier putting q^(2e) in the progression −1 mod 5 (otherwise a smaller such multiple appears before the terminal). Thus s∈{1,4}. If s=4, q is odd, 4 is an earlier modulus, and g is divisible by 4, whereas Q=2q^e is not. Hence s=1 and Q=q^e.

Suppose e≥2. If q^(e−1)>4, the least multiplier of q^(e+1) in the progression is at most 4, so q^(e+1) occurs before q^(2e) and divides g, impossible. The remaining prime-power possibilities with q^(e−1)≤4 are Q=4,8,9. Of these, only 8 satisfies Q²≡−1 mod 5, and 8 is not in the even-index Lucas sequence (it lies strictly between 7 and 18). Hence e=1. The only prime Lucas value at most 5 is 3, but at D=9 the overlap gcd(9,4)=1. So q>5.

Conversely for a prime even-index Lucas q>5 the identities give q²≡−1 mod 5. A positive multiplier at most 4 puts q into the progression before q², so g=q, and the Fibonacci summands solve the criterion. For any given q this supplies a reduced congruence class containing infinitely many denominator primes p, as in the CRT theorem, not infinitely many terminal rows.

## Atlas transfer

The [Lucas summand-graph card](https://github.com/eliottcassidy2000/abstract-structures/blob/5dfc170a82df742859fad6e2ecaf8bb3401aa5d5/abstract-concepts/lucas-summand-graph-fresh-square-type-ii.md) matches the compatible pair with existing Fibonacci summands. The new invariant is the exponent fraction in the **whole** prefix overlap: at least half of each terminal exponent being visible implies exact equality g=√D on any successful witness. Sources distinguish visibility of prime powers, visibility of the pair sum, and actual existence of the three denominators. The general Type II setting is the primitive reciprocal parameterization in [Elsholtz–Tao, §2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A1AB4837F744ED30E0F1243E65C2B646/S1446788712000468a.pdf/counting-the-number-of-solutions-to-the-erd-s-straus-equation-on-unit-fractions.pdf#page=14); the overlap-square criterion is specific to the fixed full prefix.


## Uniform cutoff: cubic in the numerator, quadratic in the row index

Suppose D>(m−1)³ and the terminal is compatible. It has a fresh prime power, since otherwise g=D while a+c≤Y+1<D. Every fresh exact prime power q^e has cofactor s≤m−1 (the least-multiplier argument). Two different fresh prime powers would have product at least (D/(m−1))²>D, impossible. Thus there is exactly one.

The cofactor s divides L, since some multiple of s in the progression is at most s(m−1)<D. If e≥2, put r=ceil(e/2). Since floor(e/2)/e≥1/3,
```
q^(e−r) ≥ (D/s)^(1/3) > (m−1)/s.
```
Hence (m−1)q^r<D, so a multiple of q^r occurs earlier too. Consequently D=s q^e divides g², and the theorem applies. Thus beyond D>(m−1)³ the only compatible terminal forms are a fresh prime q with cofactor s and the exact cofactor test s|a+c, or the m=5 Lucas-prime square. In the exponent-one case g=s, so the test is also sufficient; there is no new search over p. In particular the remaining exceptional window has Y≤((m−1)³+1)/m, quadratic in m. One can keep the sharper bound D≤(m−1)³/s² on any non-square-overlap terminal with fresh exponent at least two, by tracking s in the same inequality. This shortens the [previous fifth-power cutoff](https://github.com/eliottcassidy2000/math/blob/730ec753e93e27c28f7e54e2e2a6b14a3742f3f8/research/erdos_straus_no_fresh_even_powers_multiple_four_numerator_20261214.md).

An exact independent prefix replay with 4≤m≤40 and 1≤Y≤520 computed g by accumulating gcd(D,mv−1) with lcm. Of 19,240 rows, 7,788 had D|g². Enumerating coprime divisors of Y gave only (m,Y,D,g)=(5,10,49,7) and (5,442,2209,47), with pairs (2,5) and (13,34). This tests the overlap formulation directly rather than selecting prime-power rows beforehand.
