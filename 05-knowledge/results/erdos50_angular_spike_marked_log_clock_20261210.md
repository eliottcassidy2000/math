# The marked log-clock inside an Erdős #50 angular spike

This continues [Euler's angular spike law and last-singleton estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796909111285029) and [tagged prime-erasure clocks](https://github.com/eliottcassidy2000/math/commit/f4c54529367a04cac9173de078b0b70efa681700). It gives a scale law at a spike, not the O(h) landing estimate relevant to a positive finite derivative.

Let p be independently selected with probability 1/p. Give each reduced class a mod M a unit vector v_a and sum the selected terms −log(1−1/p)·v_a. Finitely many primes dividing M may also be sampled, with arbitrary fixed directions. Fix a finite-address spike x of finite nonzero address weight, and condition on the ball event B_h={||Z−x||<h}. Put L=log(1/h). Use cutoff Q for the exact finite core and Y_h=h^(-1)L² for the distant tail.

**Marked process.** In the limit h→0, then Q→∞ in the finite-core approximation, the process of selected primes beyond Y_h with coordinates (log p/L,p mod M) converges conditionally on B_h to a marked Poisson process on (1,∞), with intensity
`dt/t × uniform measure on (Z/MZ)^×.`
The finite address is independent of this limiting process, with its own law proportional to Euler's weights Π_(p in address)(p−1)^(-1). Convergence of the process is tested on compact log-scale intervals with endpoints strictly above 1, and it also controls the first point by tightness. If primes dividing M are omitted rather than included, the conditional process is unchanged; the scalar spike prefactor is multiplied by Π_(p|M)(1−1/p)^(-1).

In particular the first selected tail prime P satisfies
`P(log P/L > u | B_h) → 1/u   (u≥1),`
and its residue mark is asymptotically uniform and independent of this Pareto variable. The actual logarithmic radial distance log(1/||Z−x||)/L tends to the same law, independent of the limiting direction. Equivalently, at such a spike the conditional probability of falling in the much smaller centered ball of radius h^u tends to 1/u; the stronger result keeps all subsequent scales and marks jointly instead of only one nested radius.

## Reduction and proof

Use the last-singleton concentration estimate from the linked angular proof in its finite-core form: the spike event, at cost o(1/L) in the two-stage limit, is the union of exact core addresses up to Q with no selected primes on (Q,Y_h]. The estimate first uses a lower cutoff h^(-1)L^(-2); the intervening product mass costs o(1/L) when there is already an empty gap to that cutoff. Conversely the tail beyond Y_h has expected norm O(1/(Y_h log Y_h)) so an exact core and the empty gap land in B_h with conditional probability 1−o(1). This approximation transfers joint bounded test functions, not just total probability. For the core, independence gives a factor Π_(p≤Y_h)(1−1/p) times the address weight, so the conditioned law weights exact core addresses as stated. As Q increases this exhausts the finite addresses of the spike. Tail selections are independent of the core and the empty-gap event.

For an interval 1<a<b and fixed reduced residue, the sum of probabilities of selections with h^(-a)<p≤h^(-b) tends to (log b−log a)/φ(M), by prime number theorem in progressions and partial summation. The sum of squares of these probabilities tends to zero. The Laplace transform of independent Bernoulli selections therefore tends to the Poisson Laplace transform, jointly on disjoint intervals and marks. The empty-interval probability from Y_h to h^(-u) tends to 1/u by Mertens, so the first point is tight and converges to the first point of the same marked process.

Given this first tail prime P, later indicators are still independent and their expected total norm is O(1/(P log P)). Relative to the first term, which has norm comparable to 1/P, the remaining norm is o(1) in probability, uniformly for P≥Y_h. This follows by Markov, using threshold 1/sqrt(log Y_h) in relative units. Thus the distance's logarithmic exponent equals log P/L+o_P(1) and its direction approaches v_(P mod M). No assumption that tail terms point in a common half-plane is needed. For the signed mod-5 law, the two signs give equal limiting direction mass and independent Pareto radial exponents.

The theorem remains at the 1/log spike scale and does not establish the full Erdős #50 local law.
