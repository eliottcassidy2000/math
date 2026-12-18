# The all-cut Nyquist threshold and its exact one-tick deficit

Extend [the singleton and pair obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f0592e8177040372995a438586f06f5e5e7cfa70/sources/artin-finite-character-port-budget.md) and the [three-port two-tick clock](https://github.com/eliottcassidy2000/math/blob/a461b7297c91867530ca2eea3d02dffed578faed/research/integer-valued-artin-grid-clock-exact-poisson-root-budget.md#a-two-tick-simplex-clock-with-no-nyquist-revival). Take r≥3 nonnegative integer port times K_i summing to T; unused time is a named port. At the Nyquist frequency, a nonempty proper subset S reports E[(-1)^(∑_{i∈S} K_i)]. The sharp statements are:

- All proper-cut values can vanish **first at T=r−1 ticks**.
- One tick short, at T=r−2, the minimum possible worst proper-cut magnitude is **1/(2^(r−1)−1)**. The attaining parity law is unique, even without exchangeability.
- Both bounds have exchangeable lifts that keep the sharp **singleton** integrated budget T/r at each port (units π per tick). No claim about their higher-cut integrated budgets is needed.

## Fourier obstruction and sharp parity law

Write B_i=K_i mod 2. The reachable B form exactly the vectors of parity T mod 2 and Hamming weight at most T. Every such vector lifts by filling the slack with pairs of ticks. The affine parity hyperplane has m=2^(r−1) vectors. Its characters are ordinary subset characters with S and its complement identified up to a known sign; the trivial row corresponds to the empty/full pair. Therefore vanishing of all proper-cut rows forces the uniform law on the entire parity hyperplane. For T=r−1 this entire hyperplane is reachable. For every smaller T it misses its highest-weight vectors: the largest possible hyperplane weight is r if T≡r and r−1 otherwise.

At T=r−2 exactly one of its m vectors is missing, the all-ones vector b*. Fourier inversion at b* gives 0=1+∑ χ(b*)·Eχ(B), summing over the m−1 nontrivial characters, with m cleared from both sides. The triangle inequality gives the bound 1/(m−1), and equality forces every signed nontrivial coefficient to be −1/(m−1). This proves uniqueness. The uniform law on the m−1 remaining vectors has exactly these coefficients, by subtracting the missing atom from the uniform hyperplane sum. At r=4 the seven reachable parity states are the zero vector and the tetrahedron’s six edges. All seven nonzero Fourier characters have magnitude 1/7, unlike the four-port singleton-optimal half-set clock, whose pair leakage is 1/3.

## An integrated-optimal lift on the same grid

After choosing B uniformly as above, choose (T−wt B)/2 of its zero positions uniformly and add two ticks at each. This is possible because T≤r−1 and the slack is even. The law is exchangeable and K_i∈{0,1,2}. Its mass at one tick is p₁=1/2 at T=r−1 and p₁=(m/2−1)/(m−1)<1/2 at T=r−2. Its mean is T/r and hence p₀−p₂=1−T/r>0. The marginal polynomial p₀+p₁z+p₂z² has no interior root: nonreal roots have squared modulus p₀/p₂>1; if real, the roots are nonpositive and at most one has modulus <1, and P(−1)=1−2p₁≥0 rules out that case. The linear case follows directly from p₀≥p₁. By the [root-budget identity](https://github.com/eliottcassidy2000/math/blob/a461b7297c91867530ca2eea3d02dffed578faed/research/integer-valued-artin-grid-clock-exact-poisson-root-budget.md), each marginal attains its exact mean-time budget. The sum of the r mean times bounds the minimum over the r integrated singleton readings, so T/r is optimal.

At the full parity threshold the marginal polynomial factors as

    (1+z)·[(r+2)+(r−2)z]/(4r).

Thus singleton integrated optimality and the finite quotient cancellation are certified by different mechanisms: a root location and a flat binary Fourier register. On the one-tick-short grid the missing state appears with equal magnitude in every nontrivial quotient character. Compare [the hidden named quartet XOR](https://github.com/eliottcassidy2000/math/blob/7a360807076335e0f064b00480e8a1b3d191b982/research/split-witt-five-name-pair-only-xor-width.md): there one Fourier coordinate is unreported, whereas here one physical state is absent and therefore forces every nontrivial coefficient at the optimum.

Integer Walsh replay for r=3,…,13 covers both horizons. At r=13 it gives 4,095 reachable masks with numerator magnitude one a tick short, then 4,096 masks and zero nontrivial numerators. These are grid theorems, not continuous all-cut thresholds or an Artin divisor-location result.
