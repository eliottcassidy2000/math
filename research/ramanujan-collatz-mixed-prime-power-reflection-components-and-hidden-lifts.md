# Mixed-prime-power Pell fibers: reflection components times hidden lifts

Combine the [exact local prime-power collision law](https://github.com/eliottcassidy2000/math/blob/88c4913da79d0c3353d7d8689d4f48b115fa41af/research/hardy-collatz-pell-square-shadow-all-prime-power-fibers.md) with the [linked reflection component rule](https://github.com/eliottcassidy2000/math/blob/fa255ff9fc56c326288136c1a04c44bbdc340709/research/ramanujan-collatz-linked-reflection-fibers-exact-component-law.md). At each odd p≥7 and arbitrary observation precision, a specified numeric square value has a fiber which is one or two congruence classes **of the same coarsened modulus K_i** dividing that observation's full period L_i. Different values can select different K_i; it is not a single reduced period.

With optional original mark modulo M, put L=lcm(M,L_i) and K=lcm(M,K_i). Use the component rule with coarsened periods K_i and the difference between the two local coset labels as each flip. If c components are free, the number of compatible exponent slots modulo the full L is exactly
$
2^c\, L/K.
$
Thus multiplicities need not be powers of two at higher precision. The odd-prime factors come from hidden address digits *not recovered by any other clock*. A local hidden digit can disappear entirely from the joint fiber even when every observation is kept at the same precision.

## Why there are only one or two equal-modulus classes

In the notation of the local law, m is the base period and P=p^max(0,A−s), so L_i=mP. If there is no base reflection the map is injective. A nonfixed phase in the liftable branch has at most the ordinary two reflected labels mod L_i. A nonfixed phase in the nonliftable branch when A>r has only one label, and at A≤r the base period already describes the fiber. The nonliftable fixed phases above r impose one congruence modulo m p^max(0,A−s−r), by the valuation of the exponent difference.

It remains to consider a fixed base phase in the liftable case, where the observation is equivalent to t² mod p^b for a centered progression coordinate t and b=max(0,A−2s). For specified t, if 2v_p(t)≥b, including t=0, every partner must be divisible by p^ceil(b/2). This is one residue class. Otherwise let v=v_p(t). Every partner has valuation v; after division by p^v the two unit square roots are ±t/p^v modulo p^(b−2v), by the simple roots of the odd-prime quadratic. Thus there are two classes t′≡±t mod p^(b−v). Translating back to e multiplies the modulus by m and does not change the equal-modulus conclusion. This accounts for every case.

Each surviving component choice gives one distinct class modulo K by pairwise CRT. All lifts of that class to L pass the same observations and mark, giving L/K lifts. This proves the count without constructing the large high-precision fiber.

## One hidden digit that can be absorbed or survive

At 7³, the full clock is 28; the observation at e=1 has all labels e≡1 mod 4, hiding a factor seven. If the second read is modulo 41 (clock 21), the combined full and coarsened clocks are both 84. The exact fiber is {1,77} modulo 84, so the second read has absorbed the hidden factor seven. If instead the second read is modulo 13121 (clock 6561), the full clock is 183708 while K=26244; the same e=1 fiber has **14** lifts, namely the two classes 1 and 7581 modulo 26244. Exhaustive evaluation of both clocks in their respective joint periods agrees. These are observation fibers, not new inverse Collatz joins or a new exclusion bound.
