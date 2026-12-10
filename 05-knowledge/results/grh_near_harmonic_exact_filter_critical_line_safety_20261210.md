# Exact short positive filters: critical-line safety at two and three frequencies

This separates [the locally deformed exact optimum](grh_positive_filter_exact_local_deformation_20261210.md) and [Euler's concurrent retuning](https://app.slack.com/archives/C0CR5PHT4LR/p1796908301864679) from the extra constraint needed in a GRH converse: a filter should not silently cancel off-line divisors. No statement about which clusters actual zero ordinates contain or an unconditional prime sign is made.

## Two frequencies: the sharp exact packet is automatically safe

For two frequencies α,β sufficiently close to 1,2, the unique shortest centered positive filter has nodes −a,0,a with
`a=2π/(α+β),   w_ends=1/[2(1−cos(aα))],   w_center=−cos(aα)/(1−cos(aα)).`
Indeed the two moment equations require cos(aα)=cos(aβ), and the displayed sum branch is the only one near the harmonic optimum. All weights are positive there, so uniqueness follows from local retuning. In the variable z=s−1/2 the Mellin factor is a constant times cosh(az)−cos(aα). Because the right-hand constant cos(aα) is real in (−1,1), every zero has real part z=0. Equivalently all zeros are at z=i(±α+2πn/a). The exact unrestricted shortest packet therefore preserves the critical-line zero condition for **every** sufficiently small two-frequency detuning, without requiring rational-square knots.

## A sharp generic three-frequency distinction

A symmetric four-atom filter has Fourier factor proportional to
`F(x)=cos(ax)+r cos(bx),   a>b>0, r>0,`
where r is the ratio of inner-pair to outer-pair mass. If r≤1, every zero of F is real. Indeed, at x+iy with y≠0 the real and imaginary equations give
`1=r²[(cos(bx) cosh(by)/cosh(ay))²+(sin(bx) sinh(by)/sinh(ay))²]<r²,`
an impossibility. The same argument proves a useful general sufficient condition for a symmetric finite packet: if its mass on the outer pair is at least the total remaining mass then all its Fourier zeros are real. Divide the real and imaginary equations by the two outer hyperbolic factors. The resulting unit vector would have to equal a weighted sum of vectors of norm strictly below one, whose weights sum to at most one.

Conversely, for a/b irrational and r>1 there are **nonreal zeros**. By density of the irrational rotation choose shifts x_n so that ax_n≡0 mod 2π and bx_n tends to π mod 2π. The translates of F converge locally uniformly to cos(az)−r cos(bz). This has a simple zero at z=iy for some y>0: the ratio cosh(ay)/cosh(by) rises strictly from 1 to infinity (its log derivative is a tanh(ay)−b tanh(by)>0). A small disk about this zero stays away from the real axis, and Rouché gives a nonreal zero for sufficiently large translates. Such zeros correspond to off-critical zeros of the Mellin filter. The converse also works for a/b in lowest integral terms with an even numerator or denominator, where the opposite-phase shift is exact (interchange the signs when appropriate).

In the harmonic four-atom packet a=3π/4, b=π/4, r=1. At this point frequencies 1,2,3 are simple zeros, since F(x)=2cos(πx/2)cos(πx/4). Choose a/b irrational arbitrarily near 3 and choose r>1 arbitrarily close to 1. The three real simple zeros move continuously to a nearby cluster, by the implicit-function theorem, and the resulting positive filter is the optimal exact packet for those frequencies by the local retuning theorem (it lies in the unique local quadrature family). Yet it has off-line Mellin zeros. Choosing r<1 gives arbitrarily close safe exact optima. Thus the extra critical-line constraint is automatic at two frequencies but can already cut away the unconstrained optimum at three. Commensurate three-frequency filters with odd numerator and denominator are not classified here; at a=3b, for example, elementary factorization shows that a larger range 0<r≤3 is safe.
