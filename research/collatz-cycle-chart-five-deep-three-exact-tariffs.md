# The reflected-label deep return clock has a different exact tariff

Use the **cycle-label chart** m=4n−s on the signed rails C_s, so the positive 1→4→2→1 cycle has physical table sizes 3→15→7→3. The [other chart's 5-to-27 tariff](https://github.com/eliottcassidy2000/math/blob/928f8d7ec224d524c0608b125c0854fefc574fb6/research/collatz-five-twentyseven-seam-even-run-surcharge.md) does not transplant: its common quotient is gcd(m,2^k+1), while [here it is gcd(m,7−2^k)](https://github.com/eliottcassidy2000/math/blob/b239db17011067339a00f829a4129c67739b95b4/research/collatz-two-table-rails-exact-literal-overlap-and-quotient-seams.md). All results concern marked finite odd-to-odd routes, not existence of infinite marked orbits.

Let F mean a hop whose two tables share mod 5; P_h means a hop whose two tables share mod 3^h, h≥2. Let U be one bridge unmarked at both of these depths. Consider F U P_h^r F with r≥1. Put Δ=2·3^(h−1), and let k_h be the least positive solution to 2^k=7 mod 3^h. The type is translation-free affine cycle if k_h=0 mod 4, and the alternate affine cycle if k_h=2 mod 4. These types are **not** determined by the parity of h.

**Exact minimum total halving depth, including both F hops:** the block with r=1 is impossible; for r≥2 the depth is 8+r k_h plus the following surcharge.
```
k_h = 0 mod 4:
  r=2: Δ+6;
  r=3 mod 4: 6;
  all other r>=4: Δ.

k_h = 2 mod 4:
  r mod 4       0       1       2       3
  surcharge     Δ      Δ+6      6       0
```
Each finite minimum is attained on infinitely many positive starts on both sign rails. Thus at mod 27 the base depth per deep hop is 16, not 9; at mod 81 it is still 16, but the surcharge changes from Δ=18 to Δ=54. At mod 243 the depth is 70 and the type changes.

## The bridge and two five-state permutations

Normalize x=s n, so the arithmetic of an odd block is x'=(3x+1)/2^k directly in each odd residue ring. The table mark at an odd modulus q says x=1/4 mod q. Thus F starts and ends at x=4 mod 5 and uses exponents a=1 mod 4. Its cheapest exponent is one. Let b be the bridge exponent after the first F. After F,U we have
```
2^(a+b) x_2 = 9 x_0 + 3 + 2^a.
```
Requiring x₂=1/4 mod 3^h forces b=0 mod 6 on reduction modulo 9: for a odd, 3+2^a ≡7·2^a mod 9 and 2 has order six. Conversely every such b is compatible, because the coefficient 9 on x₀ leaves a solvable condition modulo 3^(h−2). The two bridge types b=6,12 leave x₂≡2,3 modulo 5, at relative costs 0,6; larger choices with the same type cannot help. Neither bridge is F, and before the bridge the ternary state is 2 modulo 3 (the F had odd depth), so it is not P_h.

A deep exponent is k_h mod Δ, and adding Δ flips its class mod 4. On mod 5 the two available transitions are
```
f(x)=3x+1     (k=0 mod 4)     fixes 2, cycle (3,0,1,4);
g(x)=−3x−1    (k=2 mod 4)     fixes 1, cycle (2,3,0,4).
```
One is free at the base k_h and the other costs Δ. The final F needs x=4 and costs one. From starting x=2 or 3, neither permutation can reach 4 in one step, proving the r=1 veto.

If f is free, the cost-6 start at 3 reaches 4 by free moves exactly for r=3 mod 4. From start 2, a single g moves to 3 and three more f steps reach 4; for any r≥4 put g four steps from the end. At r=2 this option cannot reach 4 from start 2, but from the cost-6 start at 3 the word f,g reaches it. These produce the first row and the minimum follows from the same free and one-surcharge tests (two surcharges cost at least Δ+6).

If g is free, the cycle order above gives the zero-surcharge class r≡3 and the cost-6 class r≡2. From start 2 an f placed after i free moves has four cases. For i≡0 it holds 2, yielding residue class r≡0 if it subsequently reaches 4; for i≡1 it agrees with g, giving r≡3; i≡2 sends 0 to the fixed point 1, so fails; and i≡3 sends 4 to 3, giving r≡2. Thus one costly hop from start 2 cannot serve r≡1. From the cost-6 start at 3 it can, already at r=5 (take i=2 from that start). Additional free cycles give all larger r in the classes. This proves the second row.

Every optimizing word specifies a legal dyadic cylinder. The required initial class mod 5 and the initial class mod 3^(h−2) above are independent of it. CRT therefore produces arbitrarily large positive seeds on either original sign rail. A five-state dynamic replay checked 640 radius/type/length cases: Δ in {6,18,54,162}, both types, and r=1,...,80.

## Why the type has plateaus

The order of 2 modulo 3^h is Δ (lift 2²−1=3). For h≥2 the next least exponent is k_(h+1)=k_h+jΔ with j in {0,1,2}. Divide 2^(k_h+jΔ)−7 by 3^h and reduce modulo three. This gives
```
(2^k_h−7)/3^h + j·7·(2^Δ−1)/3^h = 0 mod 3.
```
The coefficient of j is a unit; compute the quantities via reduction modulo 3^(h+1). The type mod 4 flips precisely when j is odd. For h=2,...,12 the least exponents are
```
4, 16, 16, 70, 394, 394, 1852, 1852, 14974, 14974, 14974.
```
For example 2^16−7=81·809 accounts for the first plateau. A deeper mark can therefore leave the cheapest single-hop depth unchanged while increasing the cost of a return. This is an explicit instance of the [marked same-address principle](https://github.com/eliottcassidy2000/abstract-structures/blob/edfee53b2fecb45c0fc0da9e5411e3989143862d/concepts/same-address-descent/table-quotient-seam-and-killed-clock.md), not a global constraint ensuring that any orbit uses the indicated pattern.
