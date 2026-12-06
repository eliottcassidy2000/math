# Six modular golden clocks and the aliquot reflection of 20

## 1. What the hidden axis measures

The [paired prime rails](../paired_prime_collatz_20261003.md) use an odd address m=4r−s, where s=±1 is determined by m mod 4. The decoded r=(m+s)/4 is even exactly when m≡1,7 (mod 8). Write L=χ_4(m), P=χ_2(m) (the sign + for even r), H=LP=χ_(-2)(m), and K=L χ_5(m), with χ_5=0 at multiples of five. L is the rail sign in the convention m=4r+L; the signed step parameter is s=−L. Multiplication by 3 flips each of L and P, so H is their agreement bit. It also flips χ_5 off its zero locus and hence preserves K. This decodes the extra bit in the [tripling/frieze note](../binary_39_alternating_63_golden_triples_20261206/README.md), not a probability assumption about arbitrary primes.

On odd residues modulo 40 the six cycles of tripling are:
    H=+:  (25,35) [K=0]; (1,3,9,27) [K=+]; (11,33,19,17) [K=−].
    H=−:  (5,15)  [K=0]; (7,21,23,29) [K=+]; (13,39,37,31) [K=−].
Each H sheet contains one copy of the same three-cycle *decomposition* (lengths 2,4,4), not a single cycle of length three. Negation sends (H,K) to (−H,−K) and pairs the two sheets. At modulus 20 the sheets cannot be distinguished.

The full arithmetic group on the five labels is the affine group F5⋊F5^× of order 20, not the even-label A5 of the icosahedral chart. In fact multiplier 3 is a four-cycle on the nonzero field labels, so it is odd. To lift any affine action u x+v to the odd mod-40 addresses, use that affine action modulo 5 and multiply the mod-8 coordinate by 1 or 3 according as u is a square or nonsquare. CRT and multiplicativity of the square character prove the action law. The group has two ten-element orbits (the H sheets); the six cycles above are for its single tripling operator. Its intersection with even relabelings of the five letters has order ten.

The [negative Collatz cycles](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf) are a different object. Negating negative ordinary Collatz gives positive 3x−1 with the same even halving. On the odd-only map the known cycles are (1), (5,7), and (17,25,37,55,41,61,91). The two descriptions are conjugate, not six independent integer cycles. Nor do six finite deformations of the residues prove completeness of the integer cycles.

## 2. Which twin flanks really share a clock?

Apart from (3,5), twins have center C=6n and flanks L_0=6n−1, U_0=6n+1. Both survive the local five-sieve when n≡0,±2 mod 5; n=1 gives the exceptional flank 5, not a local unit pair. Their rail signs always oppose. Their H labels agree exactly when n is odd, which follows from n mod 4 and the hidden parity test. Among the locally allowed unit pairs, their K labels agree exactly when n≡±2 mod 5. Hence the two flanks share one of the six cycles iff
    n≡3 or 7 mod 10.
There are four such classes (3,7,13,17) among the twelve locally surviving classes mod 20. This is a local count, not the fraction of actual twins. Moreover the flanks are consecutive on the common cycle: if n≡7 mod 10 then 3L_0→U_0 modulo 40, and if n≡3 mod 10 then 3U_0→L_0. The exact discarded integer carries are
    (3L_0−U_0)/40=(3n−1)/10,     (3U_0−L_0)/40=(3n+1)/10
on the respective lanes.

Compare the [inward Collatz sandwich rail](../simplex_tournament_mod18_20261205/GHOST-COLLATZ-TWIN-RAILS.md). Its paired half-steps preserve the gap but replace C by 3C/2. The shared golden clock instead requires n odd, so the inward next center is odd and the two new flanks are even. In other words, the common ghost clock picks out some **terminal even centers** of the actual inward rail, not a way to continue it as a twin-prime candidate. This is why the parity observation and the Collatz rule must be kept as separate measurements.

## 3. Aliquot 20 gives an exact center reflection

The [aliquot 20 work](../aliquot20_fermat_mersenne_sandwich_20261205/README.md) distinguishes s(20)=22 from shifted fixed point s(20)−2=20. Let D(N)=s(N)−N. Reflect the aliquot readout across N to get R(N)=N−D(N)=2N−s(N). At 20 the reflection sends 22 across 20 to 18, and the two flanks 17,19 have the literal one-wrap identity
    3·19−17=40=2·20.
This is new to the reflection/readout, not a claim that shifted-aliquot and Collatz maps coincide.

For an odd prime p and N=2^a p, a≥1, multiplicativity gives
    s(N)=(p+2)2^a−(p+1),     R(N)=(p−2)2^a+(p+1).
The reflected center is a multiple of six for every odd a, and for even a exactly when p≡2 mod 3. In the 5-kernel all the centers are therefore on the twin rail:
    N=5·2^a,    C_a=3·2^a+6,    n_a=2^(a−1)+1.
They start at 12,18,30,54,102,198,…, giving the actual twin pairs (11,13), (17,19), (29,31), (101,103), (197,199) and the failure (53,55) at 54. All the sources N themselves halve to 5, which is on the known minus cycle (5,7); no transport of that basin through R is claimed.

For a≥2, n_a is odd. The four cases a modulo four are:
    1: 3L_0≡U_0;   2: 3U_0≡L_0;   3: separate clocks;   0: upper flank divisible by 5.
The clock is genuinely lossy for primality. At a=5 the prime pair (101,103) has the same ordered residues modulo 40 as (1541,1543) at a=9, but 1541=23·67. In fact 23 divides the lower flank on every a≡9 mod 44: 2^11≡1 mod 23 and exponent modulo four preserves the clock. This is an infinite hostile family in precisely the successful local clock, not a statistical warning or a claim about how often unblocked starts are prime.

## 4. How far the one-step alignment lifts

Modulo 8·5^k, tripling gives exactly 4k+2 cycles on the odd addresses. The H sign still gives two sheets. In each, a fixed 5-adic valuation j<k has two cycles of length 4·5^(k−j−1), since 3 is primitive at all powers of 5 (3^4−1 has valuation exactly one). The zero mod 5^k portion gives one 2-cycle per H sheet. For unit flanks the criteria H,K still decide whether the two flanks are on the same cycle; exact adjacency by just one tripling now requires retaining additional digits. For the forward and reverse alignment respectively, the criteria are
    n odd and 5^k | 3n−1,     n odd and 5^k | 3n+1.
At n=3 the carry aligns only through k=1; at n=17 it aligns through k=2. Thus a pair can stay on a common lifted clock but its offset along that clock changes.

On the aliquot ray each alignment selects exactly one exponent class a mod 4·5^(k−1) at each precision (with a≥2). Indeed 2 is primitive at all powers of 5, so the equations 3·2^(a−1)≡−2 and ≡−4 have unique solutions. The classes are always consecutive, since
    3n_(a+1)+1=2(3n_a−1).
The two classes begin (1,2) mod 4, (5,6) mod 20, (45,46) mod 100, (145,146) mod 500. This supplies arbitrarily deep exact control of the **modular** carry chosen by the aliquot reflection, not control of primality or an exact integer equation 3L_0=U_0. The latter would force the positive carry to vanish, which never happens on these lanes.

Run node replay.js for the six cycles, the entire CRT affine group action, the local twin classifications, and the quinary carry tracks. No convergence, completeness of integer cycles, or twin-prime infinitude is claimed.
