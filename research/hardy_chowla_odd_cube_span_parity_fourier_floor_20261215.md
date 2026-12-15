# The odd-step cube span has a stronger parity-resolved Fourier floor

This sharpens the lower bound in [the two-bank Chowla span calculation](https://github.com/eliottcassidy2000/math/blob/ca5c77136b4c30eceeeb573587fcaf651d7c9801/research/chowla_tournament_two_cube_banks_sharp_span_20261215.md). Let s≥2, take positive odd steps with distinct subset sums, and let S be their sum. There are K=S+1−2^s holes in [0,S].

- **Even s.** If S≡0 mod 4, K≥2^(s/2+1)−3. If S≡2 mod 4, K≥2^(s/2+1)−1.
- **Odd s.** If S≡1 mod 4, K≥2^((s+1)/2)−2. If S≡3 mod 4, K≥2^((s+1)/2).

**Proof.** Put P(z)=∏(1+z^h) and I(z)=∑_(0≤j≤S) z^j. Because the subset sums are distinct, I−P is the hole mask. At z=i, its real part is holes in class 0 minus holes in class 2; its imaginary part is holes in class 1 minus holes in class 3. These two imbalances have *different budgets*. Flipping any one step pairs even and odd subset sums, so P has exactly 2^(s−1) exponents of each parity. If S is even, the hole budgets are (K+1)/2 on even exponents and (K−1)/2 on odd exponents. If S is odd, each is K/2.

Every factor at i is 1+i or 1−i. When s is even, if b of the steps are 3 mod 4, the argument of P(i) is (s−2b)π/4. Since S≡s−2b mod 4, P(i) is real for S≡0 and imaginary for S≡2, with magnitude 2^(s/2). The full interval mask is respectively 1 or i. Thus just the matching parity class must supply ≥2^(s/2)−1 holes. Converting the appropriate parity budget gives the two bounds. When s is odd, the absolute real and imaginary parts of P(i) are each exactly 2^((s−1)/2). The full mask is 1+i for S≡1 or zero for S≡3; the even and odd budgets then give the two asserted floors.

For s=4 this proves **m₄≥20** without enumeration, attained by (1,3,5,11). In the studied two-fixed-bank geometry it recovers exact threshold H₄=31. The even-order bound nearly doubles the hole correction to the information floor 2^s−1. It does not close the asymptotic gap between this additive correction and the known constant-factor constructions. This distinction is the same marked-input principle as the tensor example: the complex moment alone gives a total amplitude, while the parity sidecar tells which half of the interval must pay for it.
