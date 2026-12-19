# Random q-symbol rules: moving backgrounds change the frontier loss exponent

Extend [Cauchy's fixed-background random-map calculation](https://github.com/eliottcassidy2000/math/blob/e541507cf8e8b85de2f06050848b31b8b9ed69c4/research/cauchy-cellular-automaton-outer-frontier-arbitrary-alphabet.md) and the [binary all-background census](https://github.com/eliottcassidy2000/math/blob/f982b4e39759fb7db1d554dd50b1a127a422d83f/research/hardy-all-elementary-rules-singleton-frontier-eligibility.md). Fix radius at least one and take every truth-table entry independently uniform on q symbols. Start with a fixed nonbackground singleton in the uniform zero row. An outer frontier is lost when it first fails to move at full radius speed. This studies only forward behavior at the public outermost sites.

Condition on the uniform background orbit. Let A be its transient length and B its cycle length. The two outer edges then lose independently with the same conditional probability
```
p_q(A,B) = 1−(1−1/q)^A (1−D_q(B)),
D_q(B) = (1/q) Σ_(s≥0) Π_(i=1)^s (1−(1+floor(i/B))/q).
```
The sum stops after the first zero product. Averaging over uniform rules as q→∞ gives
```
P(one nominated edge loses) ~ c q^(−1/4),
c = sqrt(π/2) · (2/3) · 2^(1/4) Γ(5/4).
P(both edges lose) ~ (π/4)·sqrt(π/2) q^(−1/2).
```
In particular a random moving background changes the one-edge loss from the fixed-background q^(−1/2) scale to q^(−1/4). The unconditional two losses are not independent: they share the background cycle length.

## Conditional counting

The truth-table rows queried by the two edges have exactly one nonbackground symbol, in opposite extreme positions. Since the neighborhood has length at least three, these are disjoint from each other and from all constant rows, even as the background symbol varies. Moreover a background value and the active edge symbol together identify a row uniquely. During the A distinct transient layers there is no repeated edge/background pair, so survival costs one factor 1−1/q each time. At entry to the periodic background, the conditional frontier symbol is a nonbackground value, and subsequent probabilities do not depend on which value it is.

On cyclic layer B, transition i enters a layer with floor(i/B) previously visited live symbols if no prior absorption or repetition has occurred. Exactly one output (the next background value) kills the frontier; hitting a previously visited live symbol makes the deterministic in-layer state recur, so it survives forever; all other choices continue. This gives D_q(B). Setting q=2 yields D_2(B)=1−2^−B; mixing the three background types recovers the binary counts.

## Asymptotic mixture

When B/√q stays in a compact positive interval, put s=x√(qB). The log survival product is −s²/(2qB)+o(1) uniformly for bounded x: the floor and additive term cost O(s/q), and the square-error sum in the logarithm is O(s/q² + s³/(q²B²))=o(1). For all B use the lower hazard (1+floor(i/B))/q ≥ i/(qB) to bound the product by exp(−s(s+1)/(2qB)), and thus D_q(B)≤C√(B/q). It follows that q^(1/4)D_q(B) tends to sqrt(π/2)√(B/√q) in the compact regime, with the bound just given available off compact sets.

The constant truth-table rows constitute a uniform random mapping of the alphabet. If H is the number of distinct background symbols visited before the first collision, P(H>k)=Π_(j=1)^k(1−j/q); given H, the collision chooses each previous symbol uniformly, so B is uniform on 1,...,H and A=H−B. Hence (H/√q,B/H) converges to independent Rayleigh(1) and Uniform(0,1) variables, say (V,U). The same birthday bound controls all moments. The transient loss is at most A/q, negligible on the q^(−1/4) scale, also in L². Therefore the first and second moments of q^(1/4)p_q converge to those of sqrt(π/2)√(VU), which evaluate to the displayed constants. The second moment is the probability that both edges lose because independence holds before, not after, averaging over the background.
