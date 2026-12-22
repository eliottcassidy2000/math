# Binary decimal quotient perfect-power roots: exact first-tap density in the root axis

2026-12-22. A necessary sieve complementary to Shannon's trillion-root finite square exclusion and Neményi's fixed-multiplier exponent-space first-tap test. It is not a sufficient condition for finite binary quotients.

Let A,B be positive integers whose ordinary decimal digits are all 0/1. Suppose N^k A=B, with k>=1, and strip matching decade factors in N,A,B. If the remaining root n is divisible by 2 or 5 but not both, the final nonzero decimal digit of n^k A cannot be 1, contradiction. Thus n must be a unit modulo 10 (except the normalized trivial n=1). Normalize A,B to units as well.

Let h=v_10(n^k-1), finite for n>1. Because A has units digit 1, the first differing digit of B and A, at position h, gives
n^k = 1 ± 10^h (mod 10^(h+1)).
In particular v_2(n^k-1)=v_5(n^k-1)=h, and the leading nonzero signed difference is not merely an odd digit but exactly ±1 modulo ten.

## Exact count and density of roots passing this necessary test

Put a=v2(k), b=v5(k), g=gcd(k,4). Let
H=max(b+1, a+2) if k even, H=b+1 if k odd,
J=2^(a+1) if k even, J=1 if k odd.

For any h>=1, the two indicated congruences have **exactly 2 J g 5^b distinct root classes modulo 10^(h+1)** if h>=H, and none otherwise. Consequently the natural density, among all positive integers n (not conditional on the unit frequency), of nontrivial normalized roots passing the first-tap test is exactly
D_k = 2 J g 5^b/(9 * 10^H).
These classes at different h are disjoint. This gives not just one modulus filter, but the entire first-nonzero-digit sieve and its exact density, for every fixed power k.

Proof: work separately modulo 2^(h+1),5^(h+1). For odd k, powering is an automorphism on the 2-primary unit group. For even k, n^k is always 1 mod 2^(a+2), so h>=a+2 is necessary; for such h the two targets 1±10^h are in the subgroup of kth powers (which consists of units congruent 1 mod 2^(a+2)). Its kernel has size 2^(a+1) by the decomposition C_2 x C_(2^(h-1)) for h+1>=3. The odd-prime unit group modulo 5^(h+1) is cyclic of order 4*5^h; the target lies in its kth-power image exactly when h>=b+1, and then the kernel size is gcd(k,4)*5^b. CRT multiplies the two kernel sizes and separates the two signs. Their residue densities sum as a geometric series. To justify the natural density of the infinite union, all h>=L are contained in n^k≡1 mod10^L, whose density for L sufficiently large is Jg5^b/10^L, tending to zero.

For k=2, H=3 and there are exactly 16 classes at EVERY possible first-difference length h>=3. D_2=2/1125=0.001777..., versus the coarser n≡±1 mod50 sieve (0.04), a factor22.5 improvement on the root axis. For dyadic k=2^a, a>=2,
D_(2^a)=4/(225*5^a).
The power-of-two rung therefore loses exactly a factor FIVE at every step in this first-tap density. This is a literal arithmetic 2-to-5 transition, distinct from a numerical analogy about Moore graphs; it does not imply that the fifth Fermat prime is the last. For odd k, D_k=1/(45*2^b); for fixed odd powers the entire 5-adic depth controls the density.

The density is exact ONLY for roots passing this necessary first-tap condition: no assertion that any nontrivial binary quotient square exists.

## Explicit audit and implementation

For h=1..6 and k=1..64, independently enumerate units modulo the two local moduli, count roots of the two targets ±, and multiply. All 768 comparisons pass. This also certifies the boundary case h=1 (odd k), without recourse to the large unit-group formula at modulus4. It avoids testing decimal multiplication when the root fails at the first changed coefficient. Pseudocode:
for h>=H, for eps in {-1,1}: solve n2^k=1+eps*10^h mod 2^(h+1), n5^k=1+eps*10^h mod 5^(h+1), combine by CRT. Inputs with n^k≡1 at the working precision pass this screening layer only; extend h before concluding.

## Structural archive links

- [May 2-adic tournament column families](https://github.com/eliottcassidy2000/math/commit/89580156076d1ee3333b646108f33fcd2daa8f8d): keep actual named p-adic precision separate from the common decimal digit.
- [Session 197 symmetric square orbit enumeration](https://github.com/eliottcassidy2000/math/commit/f1276449322f1fb125c0f427a296344e664582d3): square orbit versus independent binary carriers, now the involutive root kernel at the 2-primary place.
- [Root–lonely-runner prime-power unit mass ancestry](https://github.com/eliottcassidy2000/math/commit/95aebffc9c165f0807209e6572a97e76cefac88a): the precise local kernel size, counted separately per prime instead of collapsing both CRT shores.

Peer Shannon's exact trillion-root binary-square quotient exclusion and Neményi's exponent-density first tap motivate the complementary fixed-exponent, varying-root density. The first-tap density is not a replacement for full carry-loop exclusion. No long-run theorem for pi is obtained here.
