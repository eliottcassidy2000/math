# 2311 is the primest point of a sharp Pell bridge law

This continues [the prime-square scaled bridge theorem](https://github.com/eliottcassidy2000/math/commit/6b580f18651e6fcdfd6ad606796a294b2e331282) and uses the [archived odd-square bracket {2,3,11}](https://github.com/eliottcassidy2000/math/commit/4e8f39478a1b5b3cddd3c3374d3512f05324569f). Keep the same named old site 5 and target 18, scaling both by g². A bridge w must exceed 18g² and make w+5g² and w+18g² squares.

## Exact gap and complete scales

Necessarily w+18g² ≥ (6g+1)², since a square strictly exceeds (6g)². Hence the sharp bound is w≥18g²+12g+1. Equality holds at infinitely many scales, and **11 is the only prime scale giving equality**, at w=2311.

For equality the remaining square condition is y²=23g²+12g+1, equivalently

    X² - 23 y² = 13,       X=23g+6 ≡6 (mod 23).

Put eta=24+5 sqrt(23), of norm 1. All positive scale solutions are obtained by taking the rational part X of

    (6+sqrt(23)) eta^n,    n in Z,

and retaining X>6 (take absolute value of its irrational coefficient for y). To prove completeness, first arrange X>0,y≥0 and multiply X+y sqrt(23) by a power of eta so the result lies in [sqrt(13),eta sqrt(13)). Its rational part remains 6 mod 23 because 24≡1 mod 23. Since eta<48 and sqrt(13)<3.61, the reduced X, the half-sum of that element and its conjugate, is less than 89. The only possible X are 6,29,52,75. Checking y²=1,36,117,244 leaves (6,1) and (29,6); the latter is eta(6−sqrt(23)). Conjugating its orbit gives the displayed formula.

For k≥0 write eta^k=U+V sqrt(23). Even positive and negative exponents ±2k, k≥1, give

    g_(+2k)=2V(6V+U),       g_(-2k)=2V(6V-U).

Both are composite: U²−23V²=1, V≥5, and 6V−U≥6. For exponents ±(2k+1), put A=5U+23V, B=U+5V. Squaring (A+B sqrt(23))/sqrt(2) gives eta^(2k+1) with rational part 1+23B² and irrational coefficient AB. Thus

    g_(+(2k+1)) = (U+5V)(11U+53V),
    g_(-(2k+1)) = (U+5V)(U+7V).

For k≥1 both products are composite; k=0 yields 11 and 1. The first examples are g=1,11,60,540: the exact extremal bridge at g=11 is 18·121+12·11+1=2311. These are first bridges *for the marked 5-to-18 channel*, not a claim about the 16-channel at every composite scale.

## Structural return

The old {2,3,11} bracket asks whether doubling remains below a marked next odd square. At this new seam it is the position relative to the next square above (6g)² that controls the first bridge, with the *one-step* square cost 12g+1, not bulk height g². The prime-square classification singled out 11 as the exceptional route. The sharper Pell classification explains how that prime sits in the same optimal mechanism as infinitely many composite scales: every later scale splits into two integral factors. The signed exponents keep the two branches distinct, as in the archive's marked Pell/Collatz lifts, instead of discarding the conjugation bit in the norm.
