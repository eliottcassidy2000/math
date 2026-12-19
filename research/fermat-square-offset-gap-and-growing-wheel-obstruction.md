# Two uniform tests for the Fermat-prime proof route

19 December 2026. Write (F_n=2^{2^n}+1), (M=2^{2^{n-1}}), and (S=2^{2^{n-2}}) for n≥2, so (F_n=M²+1) and (M=S²). This does not prove that there are exactly five Fermat primes.

## 1. An elementary height fence on the square-discriminant lane

A noncanonical orientation (a>b>0), (a²+b²=M²+1), with offset (h=M-a>0), satisfies (b²=2Mh-h²+1). The [general rational-ray fence](https://github.com/eliottcassidy2000/math/blob/2ef3afd06338e88e294c7fc3a6dcaf3550a77d08/research/fermat-rational-ray-height-fence.md) already handles arbitrary offsets at a weaker height scale. On the special lane (2h) square, write (h=2u²), (t=2uS), and (r=t-b). Then (0<r<t) and
$
r(4uS-r)=4u^4-1,qquad r²≡1 mod {4u}.
$
The case (r=1) would give (u³=S), impossible since (v_2(S)=2^{n-2}) is not divisible by three. Consequently (r²-1) is a positive multiple of (4u), and (r>2√ u). As (4uS-r>2uS),
$
4u^4-1>4u^{3/2}S,
qquad u>S^{2/5},
qquad h>2M^{2/5}.
$
This improves the (M^{1/3}) fence obtained by using the nearest square alone. It uses the **same marked gap** (r) in the real inequality and the integral residue condition. No primitivity of the orientation is needed.

A second two-adic refinement: if (k=v_2(u)) and (3k<v_2(S)), the two terms of
$
r²-1=4u(rS-u³)
$
have unequal two-adic valuations inside the parentheses (r is odd), so (v_2(r²-1)=4k+2). One of (r-1,r+1) has valuation one; the other has valuation (4k+1). Thus (r≥ 2^{4k+1}-1) and (2u³>S(2^{4k+1}-1)). If u is a power of two, (3k<v_2(S)) gives (2u³≤S), contradicting the strict bound just proved.
If (3k>v_2(S)=m), then (v_2(r²-1)=k+m+2), so (r≥ 2^{k+m+1}-1). For (u=2^k) the right side is exactly (t-1). Since (r<t), this forces (b=t-r=1), which in the circle equation forces the canonical orientation. The equality (3k=m) cannot occur. **There are no offsets that are twice an integral power of four.**

The archived [three-neighbor sieve](https://github.com/eliottcassidy2000/math/blob/2ef3afd06338e88e294c7fc3a6dcaf3550a77d08/research/fermat-orientation-three-neighbor-odd-prime-sieve.md) applies independently. To prove the desired result by the circle route one still needs to force a second primitive orientation on every rung n≥5; excluding a special lane does not do that.

## 2. Why a growing congruence wheel plus rough height cannot settle this

For any fixed A,D>0, put X=F_n and take any (q ≤ (log X)^A) with gcd(q,X)=1. For all sufficiently large n the interval [X+1,X+X/(log X)^D] contains both a prime and a product of two distinct primes congruent to X mod q. For the prime use Siegel–Walfisz. For the product, set (H=X/(log X)^D), (L=3√ X/4), and choose primes (P≡1 mod  q) in ([L,L(1+H/(4X))]) and (R≡ X mod  q) in ([(X+H/4)/L,(X+H/2)/L]). The intervals are disjoint for large X; their product interval is inside ([X+1,X+H]). At each endpoint all moduli remain bounded by a fixed power of the logarithm of the endpoint. The uniform Siegel–Walfisz error is smaller than the interval's progression main term. See [Kedlaya, Error bounds for primes in arithmetic progressions](https://kskedlaya.org/ant/chapter-11.html).

For a literal Fermat wheel, choose (q=2^{n+2}lcm(1,\ldots,⌊ cn⌋)) for fixed c>0. Chebyshev's bound makes q a fixed power of (log X); all prime divisors of (q) are too small to divide (F_n) for large n. Any prime divisor p of (F_n) gives 2 order exactly (2^{n+1}) mod p. Moreover (p≡1\bmod8) for n≥2, so 2 is a square, and the order divides ((p-1)/2). Hence the imitation product even has both of its prime divisors congruent to (1\bmod2^{n+2}), the necessary Lucas condition. It does **not** impose the exact order of 2 at those divisors or preserve the exact integer equation (X-1=2^{2^n}).

This separates approximate size and local residue registers from the exact arithmetic occurrence. Compare the archive's [Pell-rank clock](https://github.com/eliottcassidy2000/math/blob/2ef3afd06338e88e294c7fc3a6dcaf3550a77d08/research/fermat-prime-membership-in-norm-three-pell-clock.md), [three-state Berggren Smith ladder](https://github.com/eliottcassidy2000/math/blob/2ef3afd06338e88e294c7fc3a6dcaf3550a77d08/research/berggren-fermat-witness-prime-smith-three-state-ladder.md), and [actual-prime versus wheel in affine Gilbreath tapes](https://github.com/eliottcassidy2000/math/blob/2ef3afd06338e88e294c7fc3a6dcaf3550a77d08/research/fermat-gilbreath-affine-prime-endpoints-splitting-clock.md). None supplies the missing exact occurrence.
