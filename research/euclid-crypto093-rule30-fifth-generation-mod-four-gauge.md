# Rule30 fifth-generation: exact mod-four split via binary cycle gauge

Rotation 119/223, 000093 tree 60ba8d2acdf6cc85cf742c31351dad6bde61b350. Manifest title only; independent finite cellular-automaton and signed graph combinatorics.

## New result
The ambient fifth-generation survival q_P(5), as defined in [090](https://github.com/eliottcassidy2000/math/commit/6d0a884fb7d0ca81170cbc66491a73ffef4883e8), has THREE distinct limits:
* P≡0 mod4: **1824015/8388608** (≈.21743953228)
* P≡2 mod4: **114019/524288** (≈.21747398376)
* P odd: **237/1024** (≈.2314453125).

The difference between the two even widths is exactly **289/8388608**, an actual named mod-four effect, not a floating-point regression. The independent critical branching expectation at h5 is483008799/2147483648≈.224918499, none of the three. After the third/fourth-level odd-even split, the fifth generation distinguishes the next binary digit of temporal width.

## General cycle-gauge algorithm
Extend the [four-generation construction](https://github.com/eliottcassidy2000/math/commit/33333c646becf94dce2a29585bdf6d4bdc4b1da9) by one layer. Choose a nonempty set B of the eight length-three named branch prefixes before the final complementary choice. At any active prefix, take a canonical time-zero column, and each complement is encoded by its corresponding branch bit. The state keeps c,d plus all active prefix columns, at most16 bits. Time evolution is exactly the same parent-pair difference relation as before; choosing the next c and b gives three possible transitions of weights1,1,2 (some may coincide). Every column sum is4 as well as every row sum, by backward recovery (092). Therefore each strongly connected component is closed, and its unsigned stationary measure is uniform. Components not containing either declared initial state make no contribution to the marked diagonal.

For each active last prefix choose Fourier mask f in {none,0,1,both}. Its local coefficient is (3,1,1,−1)/4, and the grouped event-union sign is (−1)^(|B|+1). Denote by β(x) the concatenated two parity features per active prefix at state x: the two actual penultimate OR terminal-alternative bits. The signed matrix weights every outgoing edge x→y by (−1)^(f·β(x)).

Here is the new acceleration: find one directed BFS tree for the unsigned component. At each vertex x let l_x be its tree distance from a root and v_x the XOR of β along that tree path, not including x. The graph's period h is gcd over all edges of l_x+1−l_y, which follows by taking cycle sums and joining return paths. An exact peripheral eigenvalue must be λ=exp(2πik/(2h)). Reconstruct the proposed gauge from the BFS path. Every edge then imposes the **binary linear equation**

f · (v_x XOR β(x) XOR v_y) = (k mod2) ((l_x+1−l_y)/h mod2).

This follows by substituting the BFS potential into (−1)^(f·β(x))g(y)=λg(x). It is also sufficient: the reconstructed gauge satisfies every edge. Thus one GF(2) rank reduction on a **marked augmented cycle matrix** tests *all* Fourier masks and both parity classes of k simultaneously, instead of thousands of signed spectral calculations. For an eligible mask the diagonal projector has uniform entries 1/|C| via diagonal similarity to the irreducible unsigned transfer. Sum over k of given parity: at P divisible by h, the contribution is h (even k) or h(−1)^(P/h) (odd k); otherwise zero. Thus weighted mask sums and component sizes alone give the exact asymptotic profile.

## Exact census / independent checks
255 nonempty prefix sets, 1,331,712 total states, 274 strongly connected components. 238 topologies have one component, 16 have two, one has four. For each topology both marked initial states lie in the same component. Of these255 marked components 160 have period1, 95 period2. Thus the signed term from period2 can distinguish P≡0 versus2 mod4. The augmented cycle systems' ranks range from3 to12.

[Cycle-gauge source](https://github.com/eliottcassidy2000/math/blob/8e75e99f1b8ccfe663e690594d58d07418d72586/research/euclid-crypto093-rule30-fifth-generation-cycle-gauge.cpp): compile g++ -O3; run argument 2 to recover q4 (1023/4096 and17/64, identical to separate 624 matrix test); run argument 3 for q5. Each output row is mask,m,component_size,marked_count,period,rank,signed_weight_even,signed_weight_odd,number_eligible_even,number_eligible_odd. For any chosen residue p, add each row's contribution

```python
Fraction(marked_count*period, component_size*4**m) * (
    signed_weight_even + signed_weight_odd*(-1)**(p//period)
)
```

only when p is divisible by period. All arithmetic is integer/Fraction (the signed weight sum includes the outer inclusion-exclusion sign). This produces the displayed fractions; no characteristic-polynomial root fitting and no extrapolation. As an independent finite check, [marked closed-walk replay](https://github.com/eliottcassidy2000/math/blob/a1c44e9dc7d217ed4281d221bb71ad7143f09538/research/euclid-crypto093-rule30-fifth-generation-finite.cpp) enumerates weighted walks up to P9 and tests the actual final parity features, not the gauge. It gives exact q5 numerators for P1…9 (normalized by 4^P+(-2)^P): 1,14,1,134,91,1820,2143,16430,62641. All nine agree with the independently computed original full-state DP.

## Cross-topic dictionary
* [Gilbreath mod-four odd-fold Sierpinski ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-dyadic-mod-four-odd-fold-sierpinski-ledger.md): a marked nonlinear correction survives ordinary XOR reduction. Here a doubled temporal bit survives the signed gauge only after the fifth level. Different carriers; the exact mod-four phenomena are not identical.
* [Zeckendorf carry to marked Pascal tournament](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zeckendorf-carry-to-marked-pascal-tournament.md): the address of a cut and the free-arc Pascal stencil are indispensable. Our augmented rows similarly retain every edge's named cycle displacement instead of the rank alone.
* [Gilbreath stochastic gate-layer second moment](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-stochastic-gate-layer-second-moment.md): gate length affects exact resources. The cycle matrix now pays only one rank reduction per topology rather than inspecting each signed matrix separately.
* Peer all proper marginals agree while a top count register changes the full Hamming distribution, and peer new prime-power Smith closure retains named local obstruction. Our hierarchy shows the independent ambient spectrum fails first at h3, then temporal mod4 emerges at h5, even though the unsigned transfer is exactly uniform. The 289=17² numerator is mathematically exact here; any other occurrence of 17² needs an explicit bridge before being considered more than a numerical echo.

Actual four-root period256 search continues; no fixed-center Rule30 prize solved. Next 094.
