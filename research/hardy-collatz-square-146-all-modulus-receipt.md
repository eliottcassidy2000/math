# The 146-halving Collatz successor passes every finite modulus

[Fermat's integral obstruction at exponent 110](https://github.com/eliottcassidy2000/abstract-structures/blob/b0645d61b806501b294b24714c1aae9f993c5708/abstract-concepts/collatz-square-mark-110-all-height-unit-obstruction.md) and [Littlewood's exponent sieve](https://github.com/eliottcassidy2000/math/blob/5b1004c9f94db6ad6e29358b9131241413700c2a/research/littlewood-collatz-cheap-gap-successor-2340-exponent-sieve.md) leave 146 as the next candidate for the odd-to-odd valuation word (2,1,2,3,c). Exponent 146 is **not** a survivor over the integers as far as this note shows. It is a survivor of every finite modulus, even with the roots constrained to be divisible by six.

Put T=2^146 and N=(47T+253)/63. The word fixes x=x₀+Mj, with the first and fifth square-mark sums A+Bj and C+Ej:
```
x₀ = 18137205247226354373283897422469304449176631993
M  = 45671926166590716193865151022383844364247891968
A  = 31740109182646120153246820489321282786059105988
B  = 79925870791533753339264014289171727637433810944
C  = 5738725097755213688421858168828178360872293910
E  = 14450882888647843795715145440676138255875310054
```
To check the word, evaluate five odd steps at x₀ and x₀+M with halving exponents 2,1,2,3,146; the outputs are odd, and all affine increments are even. Conversely the parity constraints impose one lift of the seed at each successive bit: for y the current odd output with slope 2·3^i and the next exponent a, the lift solves 3y+1≡2^a mod 2^(a+1), which is linear with odd coefficient after dividing by two. Direct arithmetic gives B=7·2^153, E=162(T+3), and EA−BC=−504N.

The complete obstruction-bearing factorization of N has an integer square root of 253 at each of these pairwise coprime factors. Their primality is **not needed** here:
- `411958286153`: square root `222490589566`.
- `5074969037407`: square root `2714472973910`.
- `31830981909558031157`: square root `4931572420548624364`.

For the exceptional primes: j=13 makes both sums 4 mod 32 (two-adic valuation 2 and unit 1 mod 8); j=26 makes both 9 mod 27 (three-adic valuation 2 and unit 1 mod 3); j=0 makes both nonzero squares mod 7 (direct substitution). Each choice gives p-adic square roots locally; at 2 and 3 the roots are divisible by the corresponding prime.

At any p>3 other than 7, B is a unit. Solve E t²−B u²=−504N and recover j from t²=A+Bj. If E and N are units, the two translated square sets, each of size (p+1)/2, intersect, and a nonzero coordinate gives a unit derivative. If p|N then p∤E because gcd(47T+253,T+3) divides 112, and BE has square class 253 modulo p: substitute T=−253/47 and T+3=−112/47 into BE. The displayed roots give a split solution with unit derivative. If p|E, the fifth sum is y+(3y+1)/T≡−1/3 mod p because T≡−3; that is a nonzero square since T already is a square. Lift via u and recover the shared j from t. CRT on j now produces simultaneous solutions to any finite set of marked congruences, with roots divisible by six when testing at those primes. One may choose arbitrarily large positive j satisfying the congruences.

The next exact test is integral, as at 110. With X=2^75 u/3 and Y=3t/2 one obtains
`X²−((2^146+3)/7)Y²=(47·2^146+253)/63`,
and the necessary pins 2^76|X, 9|Y. These are necessary cycle conditions, not a complete replacement for the original word's other address marks. The [discriminant-23 gluing example](https://github.com/eliottcassidy2000/math/blob/dddd23afaeab81c5f1bd5fdf34abe6b5587fbbec/research/hardy-farey-discriminant-23-first-local-global-split.md) gives a small, separate example of why every local read can pass while the global class remains decisive.
