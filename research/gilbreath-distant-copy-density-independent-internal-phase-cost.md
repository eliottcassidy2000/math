# Losing the shared internal phase changes the leading repeat-density coefficient

The [shared-phase model](https://github.com/eliottcassidy2000/math/blob/f214337676be1672ea49d5af0b5e4e48e432ca5e/research/gilbreath-distant-copy-repeat-density-exact-linear-term.md) uses one phase for all copies and has leading coefficient one. To determine the value of that common mark, instead draw independent pairs (v_i,θ_i) uniformly on the two-torus, with block v_i+θ_i H. Let G_m be the largest gap of their union, s=|H|, and

    C_m^ind(H) = ∫_1^(sm) −log Pr(G_m>1/u) du.

Let A_H(v) be the probability one block hits a fixed circle arc of length v, and define

    J_H = ∫_1^∞ [−log(1−A_H(1/u)) − s/u] du.

Then, with fixed H,

    C_m^ind(H) = s m(log m − log log m)
                  + m[J_H + s log s − s] + o_H(m).

This is a comparison of two random phase models, not an approximation to an integer repeat period. Just as the [linked reflection fibers](https://github.com/eliottcassidy2000/math/blob/fa255ff9fc56c326288136c1a04c44bbdc340709/research/ramanujan-collatz-linked-reflection-fibers-exact-component-law.md) change when one drops the shared exponent, the leading cost here changes when one drops the common phase.

## The arc-probability estimates

For two distinct marks a,b∈H, their positions in one block are pairwise independent uniform: (v,θ)→(v+aθ,v+bθ) is a surjective torus homomorphism. Inclusion–exclusion therefore gives A_H(v)=s v+O_H(v²). As v approaches one, write δ=1−v and require the internal pattern and the shift to lie in two short intervals inside the complement: with probability at least c_H δ² the block misses the arc. These bounds show J_H is absolutely convergent.

For the large-gap event the fixed empty arc has probability (1−A_H(v))^m. In the other direction one of the ms named points must start the gap, and the other m−1 blocks must miss its following arc. Conditional on the point's own block the other blocks are independent. Consequently, writing f(u)=−log(1−A_H(1/u)), the negative log of the largest-gap probability is bounded between (m−1)f(u)−log(ms) and m f(u). These yield tight enough estimates at small u; the critical region needs the multiplicity of possible gaps.

Take order u disjoint test arcs of length v=1/u and count the empty ones, calling the count Z. The probability a single block hits both of two disjoint test arcs is at most s(s−1)v²: use the pairwise independent mark positions and note that one mark cannot hit both arcs. The probability it misses both is thus at most (1−A_H(v))²+O_H(v²). Independence across the m blocks gives

    Var Z ≤ E Z + O_H(m v²)(E Z)²    when m v²=o(1),
    E Z ≍ u exp(−m f(u)).

The second moment bound yields the probability of at least one gap. For u=t m/log m, t fixed positive, E Z=m^(1−s/t+o(1)), so the exact negative-log rate divided by log m is (s/t−1)_+. The upper bound on this rate uses the test arcs; the lower bound uses the union bound on named starts. For any fixed T>s and u≥T m/log m, E Z→∞ and m v²→0 uniformly, so the empty-arc probability tends to one uniformly.

## Integration and a three-mark check

Write U=m/log m. Below ηU, with η>0 fixed and small, the fixed-arc and named-start bounds sandwich the integral within O(ηm)+o(m) of m∫_1^(ηU)f(u)du. This last integral equals m[s log U+s log η+J_H]+o(m). On [ηU,TU] the scaled log probabilities converge boundedly to (s/t−1)_+, whose integral over [η,T] is s log(s/η)−s+η for 0<η<s<T. Beyond TU the contribution is o(m), by the uniform second moment bound. Let η↓0 to obtain the stated coefficient.

For H={0,1,2}, on a half-turn the ordered circular gaps of the internal word are θ,θ,1−2θ; integrate the sum of their truncations at v. This gives

    A_H(v)=3v−(5/2)v²        for 0≤v≤1/2,
    A_H(v)=1−(1−v)²/2       for 1/2≤v≤1.

Then J_H=3+(log 2)/2−π/4, so the linear coefficient is 3 log 3+(log 2)/2−π/4. To check the integral, the contribution from u∈[1,2] is 2 log 2. Above 2 factor 1−3/u+5/(2u²) into (1−r/u)(1−conj(r)/u) with r=(3+i)/2, and use the elementary antiderivative (u−r)log(u/(u−r)) for −log(1−r/u)−r/u. For two marks, each block is simply a pair of independent points and the formula instead recovers the ordinary 2m-point expansion. This distinguishes a shared internal phase, fully independent marks, and independent internal phases with dependence still present within each block.
