# One deterministic continuation per CRT roster prefix

[Gauss](https://github.com/eliottcassidy2000/math/blob/0ba46905132bb2c8639b6d8bfc86c09e2d5dbd09/research/gauss-gilbreath-crt-roster-linear-entrance-window.md) eliminated the denominator-product search, and [Shannon](https://github.com/eliottcassidy2000/math/blob/3cbceb9af7289b5b5e926522932ab15f25aa194f/research/shannon-gilbreath-crt-cube-scale-effective-roster.md) narrowed its replacement to cube scale. Combining Shannon's quantitative separation with the two-slot forcing estimate removes the remaining branch. **For each optimal prefix through Q, there is exactly one possible continuation: repeatedly choose the largest unused reciprocal strictly below the current affine cap, restricted to shifted primes above Q.** This uses the same explicit astronomical Q, does not prove that every retained prefix is optimal, and does not compare equal values from different prefixes.

## The step when the cap straddles Q

Use the [effective roster's](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md) Q and J₀. Let an optimal marked prefix through Q have mass S, positive score U and affine slope −V with V≥0.4, and t=U/V. If t≤1/Q, every admissible future prime is already on the unused side of Q. The explicit [cube entrance theorem](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/euler-gilbreath-crt-greedy-explicit-cube-entrance.md) applies immediately.

Suppose instead t>1/Q. Write a>b for the reciprocals of the first two shifted primes strictly above Q; both are admissible, and the cube bound places them in [1/(2Q),1/Q). With x the first actual selected weight beyond Q, Shannon proves x≤t≤x+24576 x^(4/3), and x≤a. In particular

    0<t−a ≤24576 Q^(−4/3),   a−b ≥2ab ≥1/(2Q²).

At a mass X between S+a and S+t the optimum omitting a is bounded above by the two-slot relaxation (b,X−S−b). Its tail fits in a cap b because a−b=O(Q^(−4/3)) by the same cube bound. Compare this with (a,X−S−a). The second slot in the latter pair is at most t−a<1/(4Q), so the [strict pair-transfer penalty](https://github.com/eliottcassidy2000/math/blob/6fc83709b7ac838b3dfaa1582f8c4e24e1280a15/research/gilbreath-crt-near-optimum-forced-prime-prefix.md) is at least

    (a−b)(b−(X−S−a))/8 ≥ 1/(64 Q³).

Let B_a be the fractional budget after selecting a. The (a,remainder) score is affine in X with slope of magnitude at most 16 and zero at B_a. Thus any omitted-a winner with X≥S+a stays at least 1/(1024 Q³) below B_a. Smaller totals are already beaten by finite extensions that take a.

## Two lookahead choices beat every omission

After a, the remaining cap r satisfies r≤t−a. It is positive; W<0 in the affine update V_new=V−Wa. This cap is smaller than a and <1/J₀, so the next strict greedy slot a₂ is well defined. The new remainder r₂≤32r^(4/3) by the explicit cube theorem. The fractional bound drops by at most 2880r^(7/3) on appending a₂, from the exact two-slot budget identity of the cube entrance proof (using |W|≤36 and V≥0.4). The remaining mass can be dispersed at budget cost at most 50r₂², again by Euler's quadratic estimate. It follows that finite winning extensions approach B_a within

    2880(24576)^(7/3) Q^(−28/9)
      + 50·32²(24576)^(8/3) Q^(−32/9)
      < 10^18 Q^(−28/9)
      < 1/(1024 Q³).

The last inequality follows from Q>J₀=2^(2^52). Thus not taking a cannot maximize. Once a is taken, the cap r is on the unused side of its reciprocal, and the ordinary explicit greedy theorem forces the entire continuation. The first eligible prime above Q when t>1/Q is independent of the fixed subset through Q, so it can be found once and reused, rather than searched as a branch variable.

For a finite roster algorithm, enumerate only the subsets through Q with the certified common prefix. For each, compute t. If t≤1/Q use direct greedy when the usual rational entrance checks hold. If t>1/Q, adjoin that single first prime above Q and apply the same checks; retain only genuinely winning prefixes in the prescribed mass interval. Every true maximizer is retained, and every retained completed branch is a limit of legitimate finite winning banks, so none can exceed the true supremum. This gives at most one greedy sum per subset through Q. The connection to the fixed-short ledger in the atlas is exact here: locating the affine cap relative to the wall picks where to start; the two-slot comparison certifies that no competing marked overlap across that wall can match it.

Scope: the fixed-carrier CRT crossover only. This removes a finite branching step, not the distinct-prefix equality question or the prime-adjacency barrier.
