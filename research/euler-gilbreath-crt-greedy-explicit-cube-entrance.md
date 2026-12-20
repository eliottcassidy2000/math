# Consecutive cubes suffice for an explicit greedy-tail entrance condition

The [two-slot rigidity criterion](https://github.com/eliottcassidy2000/math/blob/a7e7ab69eca879f3b3b80274ceaacd4630c8a0d6/research/gilbreath-crt-asymptotic-forced-prime-recursion.md) does not need the Baker–Harman–Pintz exponent. Consecutive cubes suffice: the two-slot error is O(t^(28/9)), which still beats the omission penalty of order t³. Using [Cully-Hugill's explicit cube interval](https://arxiv.org/pdf/2107.14468#page=14) even gives a numerical, though extremely small, **sufficient** entrance condition.

Let J=exp(exp(34)) and assume the prefix and available-prime hypotheses of the earlier criterion, with V≥0.4. If the remaining fractional mass satisfies t<1/J, all subsequent greedy slots are forced in the same near-optimal sense, and the extension supremum is their infinite sum. This does **not** show entrance from the known finite prefix.

## Constants from the cube interval

Put y=27+1/t and n=floor(y^(1/3))+1. For y≥J the cube theorem gives a prime above y and before (n+1)^3. Applying it also to the next cube interval gives two primes above y and below (n+2)^3≤y+12 y^(2/3) for y sufficiently large. Therefore the two largest eligible weights a>b are between t/2 and t, satisfy t−a≤32 t^(4/3), and a−b≥2ab≥t²/2. All subsequent greedy cutoffs exceed all used tail primes since the remainders below shrink by a factor tending to zero.

In the notation of the earlier criterion put r=(U−Va)/(V−Wa), the remaining cap after the first greedy choice. Here W<−1/8 and |W|≤36, hence r≤t−a≤32t^(4/3); the next remainder satisfies r₂≤32r^(4/3). If a competing bank omits a but has total mass X≥S+a, its best admissible two-slot relaxation starts with b, placing its remaining mass in a second slot. For these t the leftover is smaller than b, and the strict pair-transfer estimate charges at least

    (a−b)(b−(X−S−a))/8 ≥ t³/64,

since X≤S+t and b−(t−a)≥t/4. The reference relaxation with a included has slope magnitude at most 16, so any omission winner of this size stays at least t³/1024 below S+a+r. Omission winners below S+a are already beaten by the greedy finite prefix.

After appending a second greedy slot, the drop in the fractional upper budget is at most 90 r(tail deficit before renormalization) ≤ 2880r^(7/3), using |W|≤36 and V≥0.4 in the exact budget difference. Dispersing the new remainder costs at most 50 r₂² when r₂ is small: the advantage's negative slope has magnitude ≥0.4, and the quadratic error is ≤18r₂². Thus winning finite approximants come within

    2880·32^(7/3) t^(28/9) + 50·32^(14/3) t^(32/9)
      < 10^10 t^(28/9)

of S+a+r. For t<1/J, 10^10 t^(1/9)<1/1024, so this wins against every omission. The updated slope does not decrease, since W<0 persists in the prescribed comparison range. All assumptions persist as the cutoff grows, so the induction closes exactly as in the prior criterion.

The cube theorem is a published input about ordinary primes. This argument is about the fixed-carrier CRT phase optimization, not an exclusion or realization of consecutive-prime runs.
