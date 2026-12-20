# The adjacent mixed triple is optimal even with three adaptive reads

[Euler's mixed triple](https://github.com/eliottcassidy2000/math/blob/23487efb44b017f940b9d0cb51a333b581cd4d3a/research/euler-staircase-three-read-mixed-clock-gain.md) beats every three-active strategy at the same bulk location. In fact **no mixed-parity adaptive strategy with three reads improves its first-order slope**. Fix x in (0,1), require all queried names to satisfy i/m=x+o(1) uniformly across the decision tree, and put W=2x/(π√(1−x²)). For fair versus log-odds λ/m, the optimal TV over such strategies is
```
(W/m) [(1/2+4/π²)|λ| + o_m(1)|λ| + O_x(λ²)].
```
Here W is the limiting squared active amplitude, using the central-binomial formula. A fixed read of active–inactive–active at adjacent lengths attains it. This does not optimize across different macroscopic locations or at a fixed large λ.

## Score bookkeeping on the tree

Use signs Y=2X−1; A and I denote the parity with and without fair first-order singleton response. For a fixed triple, take the derivative of its density relative to the uniform sign cube (not relative to its fair law). Every active singleton has derivative W+o(1), every inactive one zero, and all pairs are flat. Only type AAI has a nonzero triple derivative, `−h y_1 y_2 z` with y_1,y_2 active, z inactive. The source computes `h=(a_1c−a_2b)^2`, where the a's are the active amplitudes and b,c are their cross entries of M=2K−I to the inactive bit. Type AII has zero triple derivative: in the first-order determinant the two inactive rows can only use the same active column.

Normalize the first derivative by W below. Uniformly over the admissible bulk names, `0≤h/W≤16/π²+o(1)<2`, using the [Wronskian bulk estimate](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md): each cross entry has magnitude at most 2/π+o(1), with equality only at unit separation in the bulk limit. The two unit-separation entries on opposite sides have the opposite oriented signs after making the active amplitudes positive, attaining the bound.

A deterministic decision tree assigns each leaf a cylinder of three fixed names and specified signs. Its first TV coefficient is **half the uniform sum of the absolute raw density derivatives** on those leaves. No fair conditional probability or likelihood division is required, even when the two earlier signs at fair are correlated. Use padding for early stops or repeats, and convexity for randomized strategies. The O_x(λ²/m) Taylor error is uniform for a bounded-depth tree by the same [oscillator estimates](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md) as in the fixed-triple proof.

## Exhaust the two-read prefixes

Let h below be divided by W, and ignore the uniform o(1) terms.

- **AA first.** When the two active signs agree, averaging over the possible third sign gives absolute derivative 2, whether the third bit is A or I, because h≤2. If they disagree, a third A gives 1, whereas a third I gives h. The uniform average is at most 1+8/π².
- **AI first (either order).** Fix the active sign y and inactive sign z. A third inactive bit gives average absolute derivative 1. A third active bit instead has two possibilities: matching y gives |2y−hz|, and opposite y gives h. Their average is `1+(h/2)(1−yz)`. Thus at most one relative-sign branch gains anything; averaging over the second sign gives at most 1+8/π².
- **II first.** No third-order contribution is available. The average is at most 1 (read an active third bit).

The bounds apply even if the **type of the second read** depends on the first sign: for each fixed first sign, the average over its two possible second signs obeys the same bound. The third choice can also depend on both signs in all the cases above. Dividing the maximal average by two gives the claimed optimum. The fixed adjacent triple attains the two relevant bounds with h→16/π². This is a named three-read optimum on a uniform geodesic sampled at binomial time, not prime adjacency.
