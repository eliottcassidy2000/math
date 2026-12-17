# The late first-drop envelope has a sharp \(N^{-3/2}\) factor

For each of [the two marked twenty-odd Pell bridge cylinders](https://github.com/eliottcassidy2000/math/blob/137f048a5b20fdeb4c637c9e5c8bd4923fdea8ae/research/collatz-twenty-odd-pell-exponent-exact-post-bridge-densities.md), let \(N\) count **free** parity bits after the distinguished landing (consume the initially forced odd bit on the two-halving branch). Let \(F_a(N)\) be the relative natural density in the marked exponent index of seeds still at or above their seed height at every forward step through this cutoff. Then
\[
  F_a(N)\asymp_a N^{-3/2} e^{-NI},
  \qquad
  \rho=\frac{\log 2}{\log 3},\quad
  I=\rho\log(2\rho)+(1-\rho)\log(2(1-\rho)).
\]
Here \(e^{-I}=0.9659065532\ldots\). The same statement applies to the free continuation in the [step-nine marked cylinder](https://github.com/eliottcassidy2000/math/blob/f73f21f681e25de73c652ec7d3fdd236cfc42dc3/research/ramanujan-collatz-uniform-late-join-forward-cutoff.md). It proves the optimal order of the **forward envelope**, not a lower bound on joins, not an all-seed uniform stopping bound, and not Collatz convergence.

## Reduction to the exact first-hit event

If \(o\) odds and \(s\) shortcuts have already occurred, write \(a=o-s\rho>0\). For the branches above this is \(21-27\rho,\ 20-25\rho,\) or \(6-9\rho\), respectively. The exact parity register makes every free word of length \(N\) have density \(2^{-N}\); carries change only finitely many input indices at this fixed cutoff. The survival event is thus \(a+S_j>0\) for \(1\le j\le N\), where \(S_j\) sums increments \(B-\rho\) under fair \(B\in\{0,1\}\). No assumption of independence across actual landings is needed.

Change the probability of \(B=1\) to \(\rho\), making the walk centered. If \(\lambda=\log(\rho/(1-\rho))>0\), the likelihood of a path under the fair law relative to the centered law is exactly \(e^{-NI-\lambda S_N}\).

## Elementary upper bound

For either centered increment distribution \(B-\rho\) or its negative, started at \(x\ge0\), the probability of staying nonnegative through \(m\) steps is \(O((x+1)/\sqrt m)\). To see this for \(x< b=\sqrt m\), stop on leaving the strip between 0 and \(b\). Overshoots have size at most 1, so the stopped mean gives an upper-exit probability at most \((x+1)/b\); also \(Y_T^2\le (b+1)(Y_T+1)+1\) at the exit, and the martingale \(Y_j^2-j\,\operatorname{Var}(B)\) gives \(\mathbb E T=O((x+1)(b+1))\). Markov's inequality handles paths still in the strip at time \(m\). Optional stopping is justified since a run of sufficiently many moves with one fixed sign exits every finite strip, giving a geometric time bound by blocks. When \(x\ge b\), the survival estimate is immediate.

Split the walk into three independent blocks of lengths comparable to \(N/3\). On trajectories surviving and ending in \([j,j+1)\), \(j\ge0\), the first block must survive from \(a\), and the last block, read backward with reversed increments, must survive from \(j+1\). Given those two blocks, the middle-block sum must hit a specified unit interval, with probability \(O(N^{-1/2})\) by the maximum binomial atom. The product is \(O((a+1)(j+2)N^{-3/2})\). The likelihood weight on this band is at most \(e^{-NI+\lambda a-\lambda j}\); summing over \(j\) proves the upper bound. This elementary argument is a bounded-increment instance of the type of boundary estimates developed in [Caravenna and Chaumont's random-walk bridge paper](https://arxiv.org/abs/1204.6148).

## Matching lower bound by a cyclic rotation

Under the centered law, restrict to words with \(\lceil N\rho\rceil\) odd bits. Their probability is \(\asymp N^{-1/2}\) by Stirling, and their total centered increment is in \((0,1)\). In any such word, start the cyclic rotation immediately after a minimum partial sum. Before wraparound every new partial sum is nonnegative; after wraparound the positive total is added. Since \(a>0\), the rotated word survives. All words of that fixed weight are equiprobable, so at least a \(1/N\) fraction survive (each rotation orbit has at most \(N\) members). On these words the tilted likelihood is at least \(e^{-NI-\lambda}\). This gives the matching power and exponential rate.

Both estimates concern the density obtained after an integer cutoff is held fixed and the bound on the marked index is sent to infinity. They do not exchange those limits.
