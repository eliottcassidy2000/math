# The square's two diagonals have an exact critical crossover

Keep the four side tests (B_i B_{i+1}\ge T) for the sitewise powerful parts on four distinct fixed offsets. Add the diagonal tests (B_0B_2\ge A T^\alpha), (B_1B_3\ge B T^{2-\alpha}), where (A,B>0) and (0<\alpha<2) are fixed. In natural density the simultaneous tail is

    H(½,½,½,½) · T⁻¹ · K(log(AB)) · (1+o(1)),
    K(s) = 3−s/2                      if s≤0,
           e^(−s/2)(3+s+s²/8)          if s≥0.
This recovers [Hardy's two-diagonal constant 3H](https://github.com/eliottcassidy2000/math/blob/50a2b71a6071f65189a47ac1833741465bc1a6c8/research/hardy-powerful-parts-chords-and-complete-graph-tails.md) at (A=B=1,\alpha=1). The leading constant depends on the **product** of the two diagonal multipliers, not on how the two multipliers or exponents are split. It is the square-cycle Gamma overshoot integrated against a remaining interval length.

## Interval cut and the Gamma crossover

Use (L=\log T), (x_i=\log B_i), (y_i=x_i+x_{i+1}-L\ge0). Then (y_0+y_2=y_1+y_3=v), and (\sum x_i=2L+v). Solve successively for (x_1,x_2,x_3) from (x_0) and the side excesses. In particular (x_2=x_0+y_1-y_0) and (x_1+x_3=2L+y_0+y_3-2x_0). The diagonal interval is therefore exactly

    (αL+log A−y₁+y₀)/2 ≤ x₀ ≤ (αL+y₀+y₃−log B)/2.
Its nonnegative length is ((v-\log(AB))_+/2), independent of the individual side excesses at fixed (v). For every bounded choice of excesses the lower bounds (x_i\ge\log r_i) from any fixed square-removal register (\mathbf r) are eventually automatic since (0<\alpha<2).

The two parity pairs of excesses have Lebesgue volume (v^2) at common sum (v), with Jacobian one in the coordinates ((x_0,y_0,y_1,v)). The carrier density factor is (2^{-4}T^{-1}e^{-v/2}\prod_i\sqrt{r_i}). Without the new diagonal interval factor, (2^{-4}v^2e^{-v/2}) is precisely Gamma(3, rate 1/2), as in [the square tail](https://github.com/eliottcassidy2000/math/blob/4395aa49c72b2b6198b464b063805db4938e0239/research/weil-powerful-parts-even-cycle-joint-tail.md). With the diagonals its total integral is

    K(s) = (1/2) E[(V−s)₊],    V ~ Gamma(3, rate 1/2).
For (s\le0) use (\mathbb E V=6); for (s>0) integrate (e^{-u/2}(1+u/2+u^2/8)) from (s) to infinity. This also identifies the conditional limit: (v) has the Gamma law reweighted by ((v-s)_+); given (v), the two parity splits are independent uniforms and the position inside the permitted (x_0) interval is uniform.

## Passing from carriers to actual density

The monotone upper unit boxes in each (b_i\) coordinate preserve both the side and diagonal requirements. Their integrals dominate the individual discrete weights within a factor (2^4). The diagonal width is bounded by ((v+|s|)/2) regardless of (T\) or of the register, giving exponential domination of the (v>K) portion and a uniform (O_{A,B}(T^{-1}\prod\sqrt{r_i})) bound. On bounded excesses every lattice coordinate (b_i) grows exponentially for each fixed register by (0<\alpha<2), so the centered log-coordinate Riemann limit holds with vanishing mesh and null boundary planes. The joint signed square-removal kernel has an absolute half-moment, so dominated convergence yields exactly (H). This is a fixed-offset natural-density asymptotic, not a bound for individual windows.

The stop-loss integral has the same structural role as [the separate square/cube crossover](https://github.com/eliottcassidy2000/math/blob/1a950b752694f34610cee0dab7b037bbc303720b/research/riemann-erdos367-935-square-cube-critical-crossover.md): at critical scaling the tail is priced by what is left after a shared register has paid part of the test. Here the register is a Gamma side excess and the surviving quantity is literal interval length.
