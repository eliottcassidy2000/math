# Pascal blocks collapse the Angry Bird return series to six 2-adic phases

The [Angry Bird preprint](https://hexagonmath.org/pdf/2612.03566v1) displays the return series A(t)=1/(1−t² C(t+t²)), where C is the ordinary Catalan series. The conclusions below follow from that displayed series; they do not independently verify its representation-theoretic identification. Compare the archive's [Pascal–Sierpiński phase staircases](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md) and [marked Selfridge sidecar](https://github.com/eliottcassidy2000/math/blob/a25606b23c1d24fce4aa170d1abd8b8f6606440e/research/heraclitus-selfridge-rule90-noisy-sidecar-sharp-mixed-budget.md). Here the phase collapse is an exact coefficient statement, not an exponent covering or prime-gap argument.

## Pascal blocks and the parity collapse

Over F₂ the Catalan equation C(u)=1+uC(u)² gives C(u)=Σ_{k≥0}u^(2^k−1). In u=t(1+t), each of those terms becomes
`t^(2^k−1)(1+t+⋯+t^(2^k−1))`.
These are disjoint consecutive blocks covering all nonnegative degrees. Thus J(t)=(1+t) C(t+t²)≡1 mod 2, and A(t)≡(1+t²)/(1+t³) mod 2. The odd coefficients occur exactly at indices 0 or 2 mod 3. The infinite triangular-source blocks leave a three-phase trace.

## Exact eventual period and six limits

The exact equation is J=1+t+tJ². Set J=1+2V. Then V=t+2tV+2tV². In its plane rooted tree expansion, unary and binary internal nodes each contribute a factor two. A tree with n vertices has at least ceil((n−1)/2) internal nodes. Consequently v₂([tⁿ]J)≥1+ceil((n−1)/2) for n≥1. In particular J is a restricted 2-adic series (its coefficients tend to zero 2-adically).

Put P=1−t+t² and D=1+t−t²J, so A=(1+t)/D. Work modulo P in the restricted series ring over the 2-adic integers. There t²=t−1 and t⁶=1. The unique solution to the J equation congruent to 1 mod 2 is J=1−2t: two such solutions have difference annihilated by 1−t(J₁+J₂), a unit. Therefore P divides D. For clarity, division here can be done modulo each 2^r in the polynomial ring (the series truncates there), and the quotients agree on reduction since P is monic. Put U=D/P; then U≡1 mod 2, so U has a restricted inverse via geometric series. Thus P A is restricted. Furthermore, in the quotient by P the derivative gives
`J'=(1+J²)/(1−2tJ)=−2/(2t−3)`.
From D'=P'U on that quotient one obtains U=−3/(2t−3). Hence P A≡(5−t)/3 mod P. It follows that A−(5−t)/(3P) is restricted. Since
```
(5−t)/(3P) = (5+4t−t²−5t³−4t⁴+t⁵) / (3(1−t⁶)),
```
the six coefficient subsequences tend 2-adically to (5,4,−1,−5,−4,1)/3. The eventual period is exactly three modulo two and exactly six modulo 2^r for every r≥2: the six-entry limit profile already has least period six modulo four.

As a check, J≡1+2t mod 4 from the V equation. At every n≥1, coefficients of A modulo four in residue-class order are (3,0,1,1,0,3) for n mod 6. This bounded-modulus trace can be reconstructed from six registers, unlike the finite-prime covering bank, where a Boolean trace can forget genuine holes.
