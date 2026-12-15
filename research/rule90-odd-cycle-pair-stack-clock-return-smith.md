# Odd degree-two cycles turn Lucas scale loss into a doubling-return law

The [dyadic all-prime Smith ledger](https://github.com/eliottcassidy2000/math/blob/b146a2517e93dd0670ab96092babbf1fddada100/research/rule90-dyadic-pair-full-smith-lucas-prime-clock.md) is an absorbing order clock: a shift moves the affected Fourier orders up a dyadic staircase. On an odd side the shifts permute orders instead. The exact answer at every prime not dividing the side is a finite **return clock**, including when the side is an odd Fermat prime.

Let N be odd and A_m=∏_(0≤j<m)F(z^(2^j)) on the N-cycle, with F(z)=3+z+z^(-1). Fix a prime p∤N. If p=5, there is exactly one nontrivial p-primary Smith slot, of exponent m. If p≠5, take a root α of z²+3z+1 over the algebraic closure of F_p, and let d be its multiplicative order. If d∤N there is no p-primary loss. Otherwise put
```
c = v_p(Fib(d)),       ℓ = min{j≥1 : 2^j ≡ ±1 mod d},
m = ℓa+b,              0≤b<ℓ.
```
The nonzero exponents are the nonzero entries among **2b copies of c(a+1)** and **2(ℓ−b) copies of ca**. The other N−2ℓ slots are zero. When d∤N, including p=2 for any odd N not divisible by three, the zero-loss branch applies. At p=2 the golden roots have order 3, so for odd N divisible by 3 the two primitive cubic modes do pay and all other modes are units.

## Single stencil: Fibonacci, even or odd

In the quadratic order let M=[[0,−1],[1,−3]]. As in the [even-cycle argument](https://github.com/eliottcassidy2000/math/blob/6c60feec2a657b1ae2fc00a429bccfe275961712/research/rule90-pair-dyadic-stack-cyclic-five-smith.md), the cokernel of one stencil has the two-generator presentation M^n−I. For n=2h+1, multiply by the unit M^(−h). The sequence X_h=M^(h+1)−M^(−h) has initial terms M−I and −2(M−I), and recursion X_(h+2)=−3 X_(h+1)−X_h. Thus X_h=(−1)^h Fib(2h+1)(M−I). Since M−I has entry gcd 1 and determinant 5, the full one-stencil cokernel is cyclic factors Fib(n) and 5Fib(n), now for **every** n≥1. A factor equal to 1 contributes nothing.

## All unramified-at-the-side primes, at every stack depth

Over a finite unramified extension of Z_p splitting z^N−1, integral Fourier diagonalization is legal because N is a unit. At p=5 the reduced quadratic has its double root at 1; all other modes are units, and each scale pays exactly 5 at 1. At every other p the two roots are distinct reciprocals, and neither is 1 or −1. Their unique Teichmüller lifts have equal F-valuation by inversion. At cycle length d the one-stencil Smith formula gives both valuations exactly c. All other roots of unity in the original side give units unless they reduce to those same named roots, which is impossible by separability.

At scale j, the affected modes are the single inverse-doubled pair {α^(2^(−j)),α^(−2^(−j))}, where the inverse power is taken modulo d. Each affected mode pays exactly c. The unordered pairs run around a clock of period ℓ and are disjoint before the first return. Counting visits gives the claimed Smith slots. This also prices the odd prime-power cyclotomic lanes whenever the coefficient prime is different from the side prime. At an odd prime side N the excluded prime p=N in fact never pays: mod N the cyclic shift has only eigenvalue 1 and F(1)=5, so this argument settles the full diagonal for every odd prime side other than the side 5. No conclusion about primes dividing a composite odd side is asserted here.

Examples: side 7, p=13, d=7, ℓ=3 and c=1, so after four scales two modes pay 13² and four pay 13. Side 17 has ℓ=4 on any mode of order 17 because 2⁴≡−1 mod 17, halfway around the full order-eight doubling clock. For divisor 1597=Fib(17), d=17, c=1, giving six modes of exponent two and two of exponent one at seven scales. This is a Rule 90 overlap law, not a Chan–Pak or Gilbreath proof.
