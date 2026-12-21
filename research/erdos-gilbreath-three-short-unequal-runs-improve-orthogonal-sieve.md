# Unequal long runs improve the three-short wheel price

**PROVED in the admissibility model.** At dyadic depth t=2^n with n odd, let M=(t−2)/3. For three equal short gaps, the long-gap cost satisfies
    limsup log B_min / M ≤ 0.3 + (3/2) log(60/43) + (57/40) log(57/43)
                         = 1.20135456… .
Relative to t this is **0.40045152…**, improving the [equal-run orthogonal sieve](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md) coefficient log(3/2)=0.405465…. The lower coefficient relative to M is still 1. The first short gap is the only short endpoint, so it is hot by the same Pascal test. Actual consecutive-prime occurrence is not asserted.

Take D=floor(3M/20) and the successive long runs r₁=M−D, r₂=M+D, r₃=M, each preceded by A. Force A≡0 mod 6. As before, if a prime divides B, it sees at most four offsets and passes (including 2 and 3). At a prime not dividing B, normalize the long step to 1 and write c=A/B. The three cyclic arcs start at c, 2c+r₁, 3c+r₁+r₂, and have sizes r_i+1; there is also the singleton 0. At c=−M the three arcs and that singleton lie in [−M−D,0], so this alignment passes every p>M+D+1. This replaces the identical-run nesting in the [earlier weighted wheel proof](https://github.com/eliottcassidy2000/math/blob/1cdcafd1a6da5c86142e1c69b88c96e54c121e23/research/weil-gilbreath-three-short-gap-weighted-wheel-32-over-25.md).

## The two circular orders lose different numbers of shifts

For p>2M+D+3, any two arcs plus the singleton have total size less than p. Therefore in a forbidden phase no arc is contained in another; in lifted clockwise order their ends are increasing, just as their starts are. Each clockwise gap after a starting point is consequently at most that arc's size plus one, since only the singleton could fill a hole. Distinct starts are forced for the same reason.

In the clockwise order 1,2,3, lift c to x so the first gap is r₁+x; its upper bound gives x≤2 and its nonnegativity gives x≥−r₁. The next gap is then r₂+x without a wrap. The last gap p−2M−2x is at most r₃+2. So there are at most (3M−p)/2+O(1) forbidden phases of this type (take the positive part when needed).

In the opposite clockwise order 1,3,2, let the gap 3→2 be g in [0,r₃+2]. The gap 2→1 is then g+2D without a wrap, and must be at most r₂+2, giving g≤M−D+2. The first gap p−2g−2D must be at most r₁+2. Counting g now gives at most ((3M−D−p)/2)_+ +O(1) forbidden phases of this type. The reverse order loses an entire terminal band where it cannot cover the wheel. This is the gain over equal runs, in which both orders have the same budget.

## Transfer the known quadratic lower sieve

Choose fixed α>43/20 sufficiently close to 43/20, and long gap B equal to the primorial through bM with b>23/20. At primes bM<p≤αM impose the safe alignment c=−M; CRT including the mod-6 condition leaves exp((2b−α+o(1))M) candidate short gaps. The prime number theorem and the bounds above give a total tail bad mean of at most (I(α)+o(1))M/log M, where
    I(α) = (1/2) ∫_α^3 [(3−x)+(57/20−x)_+]/x dx .
The tail Bernoulli probabilities are bounded away from one. Apply the [centered-projection quadratic lower sieve](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md) with degree cutoff just above this upper bound on the mean. In its notation, the Boolean polynomial (1−S)Q² has positive independent mean of size exp(−O(M/log M)), coefficient norm exp(O(M/log M)), and degree at most (2I(α)+ε)M/log M. CRT rounding contributes exp((2I(α)+ε+o(1))M). Thus the main term dominates for b>α/2+I(α), by taking ε small. Send α down to 43/20. Evaluating the integral gives the displayed constant, which exceeds 23/20 as required for the early alignment. The same proof uses integer D throughout; bounded rounding does not change the two limiting arc losses.

The [exact equal-run wheel](https://github.com/eliottcassidy2000/math/blob/94ed5a68f8173a74a48573139f3e6618fa8eeb68/research/erdos-gilbreath-three-short-gaps-exact-wheel-and-primorial-bracket.md) was optimal for the longest homogeneous run in that layout. Here a deliberately longer middle run costs a higher forced-prime cutoff but prevents one covering order from persisting near the upper end of the sieve.
