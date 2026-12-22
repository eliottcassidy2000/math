# Mixed particle carry compiler for 9-multiple repunit squares: exact small spacings and sharp worst case

2026-12-22. Extends Riemann's/Euler's high-only 3-adic spacing and Riemann's independently obtained mixed high/low congruence (Slack 1797979141.748799). This is about the marked compiler, not a nonexistence theorem for arbitrary other tails.

Let k>=18, 9|k, and M=sum_{j=0}^{k-1}10^(jh). Subtract the 2/3 input baseline: M²*2/3 is integral, so requiring the actual output digits 6/7 gives
a_i+c_(i+1)=10c_i+6+v_i
where a is the square's triangular convolution of binary input and v is binary. Use the high/low particle-switch bands kp_i-e_i, kp_i-e_i+1, e_i in {0,1}. The cyclic phase rule is
c_(j+1)=10c_j+6+e_j (mod k)
with least residues for c, occupancy p_j=(10c_j+6+e_j-c_(j+1))/k.
Thus p_j in [0,9], and at least one positive (if all zero, c would increase strictly around the cycle). Because k>=18, every positive p_j lies strictly below k. Each supplies a freely branching ring with that occupancy: copy one complete k-word until a 01 is reached, then append 10 to make one higher consecutive k-window, immediately returning to occupancy p; for low band use the reverse 10->01. Leave >=k clocks between switches, so the sum of k consecutive occupancy windows is kp or kp+1 (high), kp-1 or kp (low). Allow an extra whole-ring wait before each swap or not; the divergence is detected by the first differing occupancy excursion, so binary choices give uncountably many input tapes. A lane with p=0 can be identically zero on either band. Independently interleave the h lanes. The bounded actual integer carry telescopes to the required decimal equality.

Iterating the affine congruence, a cyclic phase word exists iff G_h=gcd(k,10^h-1) divides one h-digit integer S=6R_h(10)+sum e_j*10^(h-1-j), where R_h=(10^h-1)/9. This is the exact mixed compiler criterion, equivalent to the existence of a finite 6/7 decimal block divisible by G_h. The result below sharpens how small h must be.

## Complete classification through spacing 9

Write k=3^v n, v>=2, 3 does not divide n. The following conditions are necessary and sufficient for a specified spacing IN THIS COMPILER (not arbitrary decimal survivors).

h | condition
1,2 | impossible
3 | v=2
4 | neither 11 nor 101 divides k
5 | impossible
6 | v=2
7 | neither 239 nor 4649 divides k
8 | among the three classes {11}, {101}, {73,137}, at most one has a prime dividing k
9 | v<=3

Proof: since G_h is divisible by 9, 6h+weight(e) must be 0 mod9. At h=1,2,5 no permitted weight in [0,h]. At h=3,6 it forces e all zero; v3(6R_h)=1+v3(h)=2 and v3(10^h-1)=2+v3(h)=3, hence exactly v=2. For primes other than 3, G_h divides R_h and already divides 6R_h. At h=4 weight three, S=7777-10^j. Because 10^4-1=9*11*101 and both 11,101 divide 7777, neither can divide S. With neither in k, mod9 is sufficient.

At h=7 weight three; 10^7-1=9*239*4649. Both latter primes are order-seven primes of 10. For either prime no triple of distinct powers 10^i, 0<=i<7, sums to zero, so neither may divide k. The 35 triple checks for each prime are exact; primality by trial division through sqrt suffices. For h=8 weight six, S=77777777-10^a-10^b with a≠b. The factorization of 10^8-1 is 9*11*73*101*137, all to exponent one beside 3. Divisibility by a non3 factor requires 10^(a-b)=-1 mod that factor. Their orders are 2 for 11,4 for 101,8 for 73 and137. Thus the difference must be odd, 2 mod4, or 4 mod8 respectively, mutually incompatible across classes. For each one class alone choose gap1,2,4, so the condition is sufficient. At h=9 weights 0 or9, S=6R9 or7R9. v3(R9)=2, so the former admits v<=3, the latter v<=2; all non3 factors are automatically present. This proves the table.

Consequently for v>=3 the first possible spacing is 4, else 7, else 8, else 9 (if v=3); only then do larger spacings need testing. For example k=27 has minimum4; 27*11*239 has minimum8; 27*11*101*239 has minimum9. These are exact within the compiler.

## Universal small-prime spacing bound, and exact worst case by 3-adic rung

Let w=omega(n), number of distinct primes dividing the prime-to-3 part. Among the first w+1 primes h>=7 at least one is suitable. Indeed for a prime h>=7, any prime l|n, l|10^h-1 must have ord_l(10)=h (order1 would force l|9; l=2,5 never occurs). Each prime l|n therefore forbids at most one such candidate prime h. Choose a nonforbidden h. Then G_h=9 exactly because v3(h)=0. A weight e with 6h+weight(e)=0 mod9 is always available: h=7 works with weight3, and h>=11 has enough slots for any residue 0..8. This proves an upper bound on spacing in terms of the distinct prime factors of n, independent of the potentially huge 3^v. No prescribed logarithmic asymptotics needed. Combine with high-only spacing H=3^(v-1), always valid since e=0 and v3(6R_H)=v, and all non3 factors divide 6R_H.

The maximum of the minimum compiler spacing over all k>=18 with fixed v3(k)=v is nonetheless EXACTLY H=3^(v-1). To attain the lower bound, take
k_v = lcm {10^j-1 : 1<=j<H}.
It has v3(k_v)=v (largest v3(j) for j<H is v-2, and v3(10^j-1)=2+v3(j)). For every h<H its G_h is the full 10^h-1, but S strictly lies between 0 and that modulus, so no mixed word can close. At h=H the high-only construction works. This proves worst-case sharpness, while e.g. pure 3^v has minimum4 for all v>=3.

Density consequence for multiples of nine k: proportion with h=3 is 2/3, and proportion with h=4 is (1/3)*(10/11)*(100/101). Thus about 96.67% admit a mixed witness by spacing four. This is just residue-density over integer k, not probability of primes or of pi.

## Archive cross-connections

- [The 24 to 3,7,11 exact odd-table CRT guard](https://github.com/eliottcassidy2000/math/commit/06c08eaeaa3ec4b4b80bd20cc4bb9775c342e29e): the finite phase packet is chosen by the prime factors that actually constrain it, not by the ambient power.
- [THM-5254 Zsigmondy odd-part wheels](https://github.com/eliottcassidy2000/math/commit/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8): exact orders of 10 distinguish the three mutually incompatible h=8 prime classes; only the prime-period label bans a candidate h.
- [July tetrahedral signed difference phase](https://github.com/eliottcassidy2000/math/commit/eb37d588e95b3678a464325e8cf622dc9b588c57): opposing local signed moves change a global cyclic return, here choosing low instead of high particle switches.

Peer Riemann's h<=4 result is independently recovered; our new work is the complete h<=9 table, universal prime-spacing bound and proof that the high-only 3-adic spacing is nevertheless worst-case sharp. No pi-specific conclusion, nor a proof that the unspaced general k multiple of 9 is rigid or nonrigid.
