# Fifth binary bit of A000568: the K4 coprime Gram and the Gilbreath carry

This extends the archived [four-bit prime-double rule](https://github.com/eliottcassidy2000/math/commit/d68166bdd0642da9fb4f40ac54e4552c8629ecef), [third-bit divisor phase](https://github.com/eliottcassidy2000/math/commit/0a481b3a309082d711dc9b211105c6ecb096f66e), [Euler's exact Pascal bridge to prime half-gaps](https://github.com/eliottcassidy2000/math/blob/0b74944456d26c9ec54c52c07ced5ec92afe11fd/research/euler-a000568-gilbreath-prime-double-pascal-bridge.md) and [Gauss's bounded-curvature wheel decoder](https://github.com/eliottcassidy2000/math/blob/9adbd85671b93f2dfed1ba5ea40d09cf61cabf29/research/gauss-a000568-gilbreath-curvature-wheel-decoder.md). The fifth digit introduces a genuinely new four-cycle comparison, but its count can be read as an even/odd Gram convolution rather than by listing quadruples.

Let U(n)=A000568(n)/2^floor(n/2), let S(n)=sum 1/(ab) over distinct positive odd coprime a<b with a+b=n, and let Q(n) be the number of distinct pairwise coprime odd quadruples summing to n, all unlabeled. All modular inverses below are of odd numbers.

## 1. Five bits for every even n>=14

    U(n) ≡ S(n) + 1[3|n](4/9)S(n/3) + 1[5|n](16/25)S(n/5)
           + 8 S(n−2) + 16(1+Q(n))  mod32.

Proof: the odd-cycle Burnside exponent after normalization is (n−k)/2+sum gcd(a_i,a_j)−n/2, with denominator valuation sum v2(m_a!). Six or more cycles vanish mod32 by the existing uniform bound k(k−2)/2−v2(k!). Two unequal cycles contribute exactly at gcd 1,3,5; equal cycles have length n/2≥7 and valuation at least5. Four cycles begin at exponent4. All distinct pairwise coprime parts contribute 16; any nontrivial gcd adds at least two bits and vanishes. A repeated pair or triple loses only one denominator bit, so only repetitions of ones can survive without a nontrivial gcd. Two repeated pairs lose two bits but some repeated part is at least five in the exceptional one-pair-ones case n≥14; if both are at least three their two gcd excesses suffice. Four equal parts vanish as well. Thus repeated profiles are (1,1,a,b) or (1,1,1,b), with a,b coprime and the first type a,b>1. They give 8 S(n−2) except that the triple-ones term has odd denominator 3b instead of b. The difference 8(1/3−1)/b ≡16 mod32 is the extra carry.

## 2. K4 perfect matching rotation reads the fifth-bit correction

For n=2m with m odd≥7, every distinct coprime quadruple has three perfect matchings. Three is odd so counting these matchings modulo two preserves Q. The two pair semiperimeters u,v in any matching satisfy u+v=m and consequently have opposite parity. Mark the even side u, so there is no division by two or arbitrary orientation.

For each squarefree odd d define a binary pair-bank F_u(d) to be the parity of distinct odd coprime pairs a<b, a+b=2u, with d dividing ab. Then define

    G(m)= XOR_(u even, 2<=u<m) XOR_d F_u(d) F_(m−u)(d).

The inner product is precisely a cross-coprimality read, since summing over squarefree common divisors modulo2 gives 1 iff the products on the two shores are coprime. The only possible repeated label between the pairs is 1. Such duplicates are counted by the residues 2u−1=3 mod4 coprime to 2m−2, excluding u=m−1 where the other pair would be (1,1). There are φ(2m−2)/2−1=φ(m−1)−1 of them, an odd number. Hence

    G(m) = 1+Q(2m) mod2.

This cancels the extra denominator carry *exactly*. In other words the fifth-bit four-cycle contribution is one binary Gram contraction between the even and odd pair banks. It requires no direct list of coprime quadruples.

In generating-function terms write E_d(z)=sum_(i>=1) F_(2i)(d) z^i and O_d(z)=sum_(i>=0) F_(2i+1)(d) z^i. Then G(2j+1)=[z^j] sum_d E_d(z)O_d(z), coefficientwise finite. This is the literal halves/evens/odds gluing at the fifth digit. If one reads the resulting j-sequence by r forward binary differences, its generating-series read is the corresponding coefficient of (1+z)^r sum_d E_d O_d. At r=2^k the Pascal multiplier reduces to 1+z^(2^k). This is the same Newton/Pascal comparison as Gilbreath; sampling the coefficient sequence only at primes is a separate index change.

## 3. Prime doubles: the missing extra bit is a four-body mark

For p>=7 prime, define B(p)=sum_(a odd, 1<=a<p) 1/[a(2p−a)] mod32. No gcd-three or gcd-five term survives. The formula becomes

    U(2p) ≡ B(p)+16 [G(p)+φ(p−1)/2] mod32.

The totient parity is exactly the **second** normalized bit of A000568(2p−2), by the older two-bit theorem at that multiple of four. Thus a single additional four-body Gram mark G plus a neighboring tournament bit restores the correct fifth digit.

B(p) depends only on p mod64 and is a bijective read of the 32 odd residues modulo64. To verify this without counting tournaments, note the individual denominators repeat at a+8 modulo32. The four inverses at a=1,3,5,7 sum to 28 mod32 for each odd p mod16, checked by eight unit rows. Raising p by32 changes no individual residue and adds four complete blocks, so B(p+32)=B(p)+16 mod32. The old mod16 prime-double formula is bijective on p mod32; these two facts prove the five-bit bijection for B.

The *raw* fifth bit need not be this corrected bit. For example prime p=11 and p=43 have different residues modulo64, but U(22)≡U(86)≡25 mod32. Also p=37 and p=101 have identical residues modulo64, and different normalized suffixes 22 and 6 respectively; the neighboring totient parity is zero at both, so the difference comes from the K4 Gram mark. These are genuine obstructions to extending the earlier four-bit rule by an unmarked fifth bit.

## 4. Next Gilbreath curvature cutoff

The corrected five-bit read recovers p mod64, hence consecutive-prime half-gap curvature (p_(i+2)−2p_(i+1)+p_i)/2 modulo32. Its absolute integer magnitude is determined if <=16. Add Gauss's single mod3 wheel bit (all three primes same residue mod3, equivalent to curvature divisible by3): the guaranteed exact bound becomes18. Neither statement requires a bound on the two half-gaps separately.

Sharpness on genuine consecutive primes, found by a sieve through 2,500,000:
- cap17, no wheel: (917003,917039,917041) and (1130827,1130863,1130929) have identical ordered p mod64 residues and magnitudes17 and15; the wheel separates them.
- cap19, with wheel: (272999,273001,273029) and (283303,283369,283397) have identical ordered p mod64 residues, both wheel bit zero, and magnitudes13 and19.

Thus the improved exact decoder, once the fifth-bit carry is supplied, propagates a larger bounded first-curvature row into the whole interior integer triangle. It still cannot infer a universal curvature bound or the prime-2 boundary.

## Exact audit

Direct arithmetic odd-partition Burnside residues agreed for all prime doubles from p=7 through p=37. The four-body count and the pair-Gram XOR were independently matched at all prime p<=101 with p>=7. In particular Q(74) even and Q(202) odd; the correction changes the fifth bit at equal p mod64.

The actual transfer is a K4 matching identity and the even/odd semiperimeter split. It extends the divisor channel, not a newly asserted formula for every bit of A000568 or for the Gilbreath conjecture.
